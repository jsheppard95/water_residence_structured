#!/usr/bin/env python3
"""
renum_pdb.py

Renumber residues in a PDB file so that the first encountered residue
gets number START (default 403), the next START+1, … up to END (default 546).
"""

import argparse

def renumber_pdb(infile, outfile, start):
    # Mapping from old residue number to new
    mapping = {}
    next_new = start

    with open(infile, 'r') as fin, open(outfile, 'w') as fout:
        for line in fin:
            if line.startswith(('ATOM  ', 'HETATM')):
                # extract original residue sequence number
                old_resnum = int(line[22:26])
                # assign new if not yet seen
                if old_resnum not in mapping:
                    mapping[old_resnum] = next_new
                    next_new += 1
                new_resnum = mapping[old_resnum]
                # rebuild the line with the new right‑justified residue number
                new_line = line[:22] + f"{new_resnum:>4}" + line[26:]
                fout.write(new_line)
            else:
                fout.write(line)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Renumber residues in a PDB file sequentially from START onward."
    )
    parser.add_argument("input_pdb", help="Path to original PDB file")
    parser.add_argument("output_pdb", help="Path to write renumbered PDB")
    parser.add_argument(
        "--start", "-s", type=int, default=403,
        help="Starting residue number (default: 403)"
    )
    args = parser.parse_args()

    renumber_pdb(args.input_pdb, args.output_pdb, args.start)
    print(f"Renumbered residues starting at {args.start} -> wrote {args.output_pdb}")
