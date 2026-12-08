import argparse
import math
from pathlib import Path

import pymupdf as fitz
from PIL import Image, ImageChops

from typeset_main_figures_1124 import (
    BLACK, BLUE, FONTS, RED, WHITE, WIDTH, funnel, label, manhattan, pie,
    read_s4, register, render_png, species_label,
)


def draw_species_panel(p, counts, header):
    label(p, 10, header, 'c', 8, style='arial-bold')
    for x, title, fill in ((367, 'Negative', BLUE), (439, 'Positive', RED)):
        p.draw_rect((x, header - 6.1, x + 7, header + 0.9), color=None, fill=fill)
        label(p, x + 10, header, title, 7)

    x0, x1 = 42.5, WIDTH - 8
    top, bottom = header + 10.5, header + 116.5
    chart = fitz.Rect(x0, top, x1, bottom)
    p.draw_rect(chart, color=BLACK, width=0.55)
    for v in range(0, 11, 2):
        y = bottom - v * chart.height / 10
        p.draw_line((x0 - 2.4, y), (x0, y), color=BLACK, width=0.6)
        label(p, x0 - 5, y + 3.4, str(v), 10, align='right')
    ax_title = 'Number of validated SNPs'
    title_length = FONTS['arial'].text_length(ax_title, fontsize=9)
    label(p, 13, (top + bottom + title_length) / 2, ax_title, 9, angle=90)

    ordered = sorted(counts, key=lambda item: (-item[1].total(), species_label(item[0])))
    pitch = chart.width / len(ordered)
    angle, label_size = 56, 9.2
    cos, sin = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    assert pitch * sin > label_size + 1
    for i, (species, c) in enumerate(ordered):
        x = x0 + (i + 0.5) * pitch
        p.draw_line((x, bottom), (x, bottom + 2.4), color=BLACK, width=0.49)
        txt = species_label(species)
        length = FONTS['arial-italic'].text_length(txt, fontsize=label_size)
        end_x, end_y = x + 1.8, bottom + 8.6
        origin = (end_x - length * cos, end_y + length * sin)
        assert origin[0] > 3 and origin[1] < p.rect.height - 3, (txt, origin)
        label(p, *origin, txt, label_size, style='arial-italic', angle=angle)

        y1 = bottom
        for direction, fill in (('neg', BLUE), ('pos', RED)):
            n = c[direction]
            if n:
                y0 = y1 - n * chart.height / 10
                p.draw_rect((x - 0.44 * pitch, y0, x + 0.44 * pitch, y1), color=None, fill=fill)
                label(p, x, y0 + 7.0, str(n), 6.6, style='arial-bold', color=WHITE, align='center')
                y1 = y0
    return header


def build_fig2(root, workbook, reference, out):
    orig = root / 'Fig2/Fig2_combined.pdf'
    with fitz.open(orig) as old, fitz.open(reference) as baseline, fitz.open() as pdf:
        p = pdf.new_page(width=WIDTH, height=702)
        register(p)
        funnel(p)
        label(p, 175, 14, 'd', 8, style='arial-bold')
        pie(p, 257, 56, 66, 17, 'Validated SNPs (n = 66)', 'In species', 181)
        pie(p, 427, 56, 34, 11, 'SNP-carrying species (n = 34)', '', 356)
        _, top = manhattan(p, old[0])
        header = draw_species_panel(p, read_s4(workbook), top + 18)
        clip = fitz.Rect(0, 0, WIDTH, header - 9)
        before = baseline[0].get_pixmap(dpi=144, clip=clip)
        after = p.get_pixmap(dpi=144, clip=clip)
        assert (before.width, before.height) == (after.width, after.height)
        a, b = (Image.frombytes('RGB', (z.width, z.height), z.samples) for z in (before, after))
        diff = ImageChops.difference(a, b)
        # Changing the canvas height can shift antialiasing by a fraction of a pixel.
        channels = sum(diff.histogram()[1:256]) + sum(diff.histogram()[257:512]) + sum(diff.histogram()[513:768])
        assert channels / (3 * before.width * before.height) < 0.003, (diff.getbbox(), channels)
        pdf.save(out, garbage=4, deflate=True)


def replace_fig2(source, new, out):
    with fitz.open(source) as prev, fitz.open(new) as revision, fitz.open() as result:
        assert len(prev) == 4
        for i in range(4):
            if i != 1:
                result.insert_pdf(prev, from_page=i, to_page=i)
                continue
            a4 = prev[1].rect
            p = result.new_page(width=a4.width, height=a4.height)
            register(p)
            label(p, 31, 32, 'Fig. 2', 14, style='arial-bold')
            left = (a4.width - WIDTH) / 2
            bottom = 57 + revision[0].rect.height
            assert bottom <= a4.height - 35
            p.show_pdf_page(fitz.Rect(left, 57, left + WIDTH, bottom), revision, 0)
        result.set_toc(prev.get_toc())
        result.save(out, garbage=4, deflate=True)
        with fitz.open(out) as check:
            assert len(check) == 4
            assert all(check[i].rect == prev[i].rect for i in range(4))
            for i in (0, 2, 3):
                assert check[i].get_pixmap().samples == prev[i].get_pixmap().samples


def quads_overlap(a, b):
    for q in (a, b):
        for edge in (q.ur - q.ul, q.ll - q.ul):
            axis = fitz.Point(-edge.y, edge.x)
            spans = [[p.x * axis.x + p.y * axis.y for p in r] for r in (a, b)]
            if min(map(max, spans)) <= max(map(min, spans)):
                return False
    return True


def check_rotated_labels(page):
    # Axis-aligned boxes overlap for diagonally set names, even when their glyphs do not.
    spans = [(line['dir'], s) for block in page.get_text('dict', flags=fitz.TEXTFLAGS_DICT & ~fitz.TEXT_PRESERVE_IMAGES)['blocks']
             for line in block['lines'] for s in line['spans'] if s['bbox'][1] > 450]
    names = [(s['text'], fitz.recover_quad(direction, s)) for direction, s in spans if 0.55 < direction[0] < 0.57]
    other = [(s['text'], fitz.recover_quad(direction, s)) for direction, s in spans if not 0.55 < direction[0] < 0.57]
    assert len(names) == 34
    for i, (name, quad) in enumerate(names):
        assert page.rect.contains(quad.rect), name
        for label_text, bounds in names[i + 1:] + other:
            assert not quads_overlap(quad, bounds), (name, label_text)


def main(root, workbook, previous, out):
    out.mkdir(parents=True, exist_ok=True)
    fig2 = out / 'Fig2.pdf'
    build_fig2(root, workbook, previous.with_name('Fig2.pdf'), fig2)
    replace_fig2(previous, fig2, out / 'Main_Figures_Combined.pdf')
    render_png(fig2, out / 'Fig2_600dpi.png', 600)
    with fitz.open(fig2) as d:
        page = d[0]
        check_rotated_labels(page)
        page.get_pixmap(dpi=170, clip=fitz.Rect(0, 450, WIDTH, page.rect.height)).save(out / 'Fig2c_preview.png')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    for name in ('root', 'workbook', 'previous', 'out'):
        ap.add_argument(name, type=Path)
    main(**vars(ap.parse_args()))
