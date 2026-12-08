"""Reorder the original truncation PDF panels; leave the comparison unchanged."""

import argparse
import re
from pathlib import Path

import fitz


PANEL_START = re.compile(
    rb"q\s+BT\s+1 0 0 1 ([0-9.]+) ([0-9.]+) Tm\s+"
    rb"/Unified_bold 8\.3 Tf 0 0 0 RG 0 0 0 rg \[<([0-9A-Fa-f]{4})>\]TJ\s+ET\s+Q"
)
OLD_ORDER = "adebcf"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    assert args.original.resolve() != args.output.resolve()
    with fitz.open(args.original) as doc:
        assert len(doc) == 1
        outer, = [x for x in doc[0].get_xobjects() if x[2] == 0]
        form, = [x[0] for x in doc[0].get_xobjects() if x[1] == "fullpage" and x[2] == outer[0]]
        contents = doc.xref_stream(form)
        items = list(PANEL_START.finditer(contents))
        assert [int(m[3], 16) for m in items] == list(range(0x44, 0x4d))
        letters = dict(zip("abcdefghi", items))
        blocks = [contents[:items[0].start()]]
        for new, old in zip("abcdef", OLD_ORDER):
            src, dest = letters[old], letters[new]
            following = items[ord(old) - ord("a") + 1]
            body = contents[src.end():following.start()]
            dx, dy = (float(dest[i]) - float(src[i]) for i in (1, 2))
            assert body.count(b" Do") == 1
            blocks.extend((contents[dest.start():dest.end()], b"\nq\n",
                           f"1 0 0 1 {dx:.5f} {dy:.5f} cm\n".encode("ascii"), body, b"Q\n"))
        blocks.append(contents[letters["g"].start():])
        revised = b"".join(blocks)
        assert revised.count(b" Do") == contents.count(b" Do")
        doc.update_stream(form, revised)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        doc.save(args.output, garbage=0, deflate=True)


if __name__ == "__main__":
    main()
