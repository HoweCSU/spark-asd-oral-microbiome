"""Place existing PDF panels without rasterizing or recalculating their data."""

import argparse
from pathlib import Path

import fitz


def place(page, source, clip, x, y, width):
    scale = width / clip.width
    box = fitz.Rect(x, y, x + width, y + clip.height * scale)
    page.show_pdf_page(box, source, 0, clip=clip, keep_proportion=True)
    return box


def retain_streams(source, stream_ids):
    copy = fitz.open()
    copy.insert_pdf(source, from_page=0, to_page=0)
    page = copy[0]
    streams = page.get_contents()
    selected = (streams[i] for i in stream_ids)
    copy.xref_set_key(page.xref, "Contents", "[" + " ".join(f"{x} 0 R" for x in selected) + "]")
    return fitz.open(stream=copy.tobytes(garbage=4, deflate=True), filetype="pdf")


def trim_tree(source, clip):
    copy = retain_streams(source, [-1])
    panel = copy[0]
    bounds = panel.rect
    for rect in (fitz.Rect(0, 0, bounds.width, clip.y0),
                 fitz.Rect(0, clip.y1, bounds.width, bounds.height),
                 fitz.Rect(0, clip.y0, clip.x0, clip.y1),
                 fitz.Rect(clip.x1, clip.y0, bounds.width, clip.y1)):
        panel.add_redact_annot(rect, fill=False, cross_out=False)
    panel.apply_redactions(images=fitz.PDF_REDACT_IMAGE_REMOVE,
                           graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED)
    return copy


def check_crop(previous, cropped, clip):
    before = previous[0].get_pixmap(clip=clip, dpi=144, alpha=False)
    after = cropped[0].get_pixmap(clip=clip, dpi=144, alpha=False)
    assert before.samples == after.samples, "The retained panel changed during cropping"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("composition", type=Path, help="R panel exported with --fig1")
    parser.add_argument("previous_fig1", type=Path, help="Original a/b PDF")
    parser.add_argument("out_dir", type=Path)
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    with fitz.open(args.composition) as composition, fitz.open(args.previous_fig1) as old, fitz.open() as final:
        assert old[0].rect == fitz.Rect(0, 0, 864, 415)
        contents = [old.xref_stream(i) for i in old[0].get_contents()]
        assert b"452 393 Tm" in contents[0] and b"/fzFrm1 Do" in contents[-1]
        a = composition[0].rect
        assert abs(a.width - 519) < 2 and abs(a.height - 213) < 2
        width = a.width
        gutter = 11
        margin = 7
        cell = (width - 2 * margin - gutter) / 2
        row_y = a.height + 16
        c_x = margin + cell + gutter
        c_crop = fitz.Rect(450, 66, 850, 378)
        body_height = c_crop.height * cell / c_crop.width
        body_mid_y = row_y + body_height / 2
        page = final.new_page(width=width, height=row_y + body_height + 7)
        a_box = place(page, composition, a, 0, 0, width)

        tree = fitz.Rect(25, 78, 283, 335)
        key = fitz.Rect(311, 225, 429, 354)
        tree_width = 164
        key_x = margin + tree_width + 4
        key_width = c_x - gutter - key_x
        with trim_tree(old, tree) as tree_pdf, trim_tree(old, key) as key_pdf, \
                retain_streams(old, range(1, len(contents) - 1)) as volcano_pdf:
            for original_crop, kept_pdf in ((tree, tree_pdf), (key, key_pdf), (c_crop, volcano_pdf)):
                check_crop(old, kept_pdf, original_crop)
            tree_box = place(page, tree_pdf, tree, margin,
                             body_mid_y - tree.height * tree_width / tree.width / 2, tree_width)
            key_box = place(page, key_pdf, key, key_x,
                            body_mid_y - key.height * key_width / key.width / 2, key_width)
            c_box = place(page, volcano_pdf, c_crop, c_x, row_y, cell)
        assert a_box.y1 < row_y and tree_box.x1 < key_box.x0 < key_box.x1 < c_box.x0
        assert abs(tree_box.y0 + tree_box.height / 2 - body_mid_y) < 0.01
        assert abs(c_box.y0 + c_box.height / 2 - body_mid_y) < 0.01

        for x, baseline, letter in ((margin, 11, "a"), (margin, row_y - 3, "b"), (c_x, row_y - 3, "c")):
            page.insert_text((x, baseline), letter, fontsize=9, fontname="hebo", color=(0.09, 0.09, 0.09))

        out = args.out_dir / "Fig1_combined.pdf"
        final.save(out, garbage=4, deflate=True)

    with fitz.open(out) as final:
        page = final[0]
        assert len(final) == 1
        page.get_pixmap(dpi=600, alpha=False).save(args.out_dir / "Fig1_combined_600dpi.png")
        page.get_pixmap(dpi=200, alpha=False).save(args.out_dir / "Fig1_preview.png")


if __name__ == "__main__":
    main()
