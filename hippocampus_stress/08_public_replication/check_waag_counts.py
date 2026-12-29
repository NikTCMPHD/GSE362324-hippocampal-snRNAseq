"""Check that the author's count assay is fully present in the HDF5 download."""

from pathlib import Path
import struct


HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'reference/2025_waag_CRS_snRNA.assays.h5'


def count_assay_extent(data):
    """Read the chunk index of assay001 in the released author file."""
    if data[:9] != b'\x89HDF\r\n\x1a\n\x00' or data[13:15] != bytes([8, 8]):
        raise ValueError('Unexpected HDF5 format for the author count assay.')
    end_of_file = struct.unpack_from('<Q', data, 40)[0]
    chunks = {}
    visited = set()

    def visit(offset, level):
        if offset + 24 > len(data):
            raise EOFError('Needs count index at byte {:,}.'.format(offset))
        if offset in visited:
            raise ValueError('The count chunk index revisits a node.')
        visited.add(offset)
        signature, kind, stored_level, nkeys = struct.unpack_from('<4sBBH', data, offset)
        if signature != b'TREE' or kind != 1 or stored_level != level or not 0 < nkeys <= 128:
            raise ValueError('Unexpected count chunk index at byte {:,}.'.format(offset))
        if offset + 24 + 40 * nkeys > len(data):
            raise EOFError('Incomplete count index node at byte {:,}.'.format(offset))
        for i in range(nkeys):
            length, mask, sample, gene, element, address = struct.unpack_from('<IIQQQQ', data, offset + 24 + 40 * i)
            if sample != 0 or element != 0 or mask != 0 or not 0 < length <= 506 * 8:
                raise ValueError('Unexpected count chunk dimensions or filter.')
            if level:
                visit(address, level - 1)
            else:
                if gene in chunks:
                    raise ValueError('Duplicate genomic row in the chunk index.')
                chunks[gene] = (address, length)

    # The inspected assay001 layout has a level-two raw-data index at this address.
    visit(1400, 2)
    if sorted(chunks) != list(range(15461)):
        raise ValueError('The index does not cover the 15,461 released gene rows exactly once.')
    maximum = max(start + n for start, n in chunks.values())
    if len(data) < maximum:
        raise EOFError('Needs {:,} HDF5 bytes; currently have {:,}.'.format(maximum, len(data)))
    return maximum, end_of_file


if __name__ == '__main__':
    required, total = count_assay_extent(SOURCE.read_bytes())
    (HERE / 'data').mkdir(exist_ok=True)
    record = HERE / 'data/gse292239_assay001_extent.tsv'
    record.write_text('required_prefix\tlogical_file_size\n{}\t{}\n'.format(required, total), encoding='utf-8')
    print('Verified {:,} bytes cover every count chunk of assay001.'.format(required))
