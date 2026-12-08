import argparse
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import pymupdf as fitz
from openpyxl import load_workbook
from PIL import Image


WIDTH = 183 / 25.4 * 72
HEIGHT_2 = 638
FONT_DIR = Path('inputs/fonts')
FONT_FILES = {'arial': 'arial.ttf', 'arial-bold': 'arialbd.ttf', 'arial-italic': 'ariali.ttf'}
FONTS = {name: fitz.Font(fontfile=str(FONT_DIR / file)) for name, file in FONT_FILES.items()}
BLACK = (0.09, 0.09, 0.09)
GRAY = (0.82, 0.82, 0.82)
PURPLE = (0.369, 0.322, 0.435)
BLUE = (33 / 255, 102 / 255, 172 / 255)
RED = (215 / 255, 48 / 255, 39 / 255)
WHITE = (1, 1, 1)


def register(page):
    for name, file in FONT_FILES.items():
        page.insert_font(fontname=name, fontfile=str(FONT_DIR / file))


def label(p, x, y, content, size=7.0, *, style='arial', align='left', color=BLACK, angle=0):
    length = FONTS[style].text_length(content, fontsize=size)
    if align == 'center':
        x -= length / 2
    elif align == 'right':
        x -= length
    if not angle:
        assert -0.25 <= x and x + length <= p.rect.width + 0.25, (content, x, length)
    point = fitz.Point(x, y)
    p.insert_text(point, content, fontsize=size, fontname=style, color=color,
                  morph=(point, fitz.Matrix(angle)) if angle else None)


def exponent(p, x, y, base, power, size, *, suffix='', align='left'):
    regular = FONTS['arial']
    exp_size = size * 0.80
    base_w, suffix_w = [regular.text_length(t, fontsize=size) for t in (base, suffix)]
    exp_w = regular.text_length(power, fontsize=exp_size)
    if align == 'right':
        x -= base_w + exp_w + suffix_w
    label(p, x, y, base, size)
    label(p, x + base_w, y - 2.6, power, exp_size)
    if suffix:
        label(p, x + base_w + exp_w, y, suffix, size)


def polygon(p, coords, color):
    p.draw_polyline(coords, color=None, fill=color, closePath=True)


def funnel(p):
    label(p, 10, 14, 'a', 8, style='arial-bold')
    widths = [145, 126, 107, 88, 70]
    vals = ['9,416,462', '5,379', '477', '66']
    descriptions = ['Prevalence-filtered SNPs', 'Bonferroni-significant SNPs',
                    'Lead SNPs after clumping', 'Validated SNPs']
    colors = [(0.09, 0.19, 0.29), (0.06, 0.47, 0.53), (0.93, 0.43, 0.32), (0.84, 0.65, 0.16)]
    for i, (value, text, fill) in enumerate(zip(vals, descriptions, colors)):
        center, y, height = 90, 24 + i * 22.0, 19.8
        left, right = widths[i] / 2, widths[i + 1] / 2
        polygon(p, [(center-left, y), (center+left, y), (center+right, y+height), (center-right, y+height)], fill)
        ink = WHITE if i <= 1 else BLACK
        label(p, center, y + 8.8, value, 9.1, style='arial-bold', align='center', color=ink)
        label(p, center, y + 16.6, text, 6.35, align='center', color=ink)


def pie(p, x, y, total, count, title, unit, legend_x):
    label(p, x, 20, title, 7.2, style='arial-bold', align='center')
    radius = 31.5
    p.draw_circle((x, y), radius, color=None, fill=PURPLE)
    arc = 2 * math.pi * count / total
    outline = [(x, y)] + [(x + radius * math.sin(arc*k/96), y - radius * math.cos(arc*k/96)) for k in range(97)]
    polygon(p, outline, GRAY)
    for val, theta, ink in ((count, arc / 2, BLACK), (total - count, (arc + 2 * math.pi) / 2, WHITE)):
        label(p, x + radius * 0.61 * math.sin(theta), y - radius * 0.61 * math.cos(theta) + 2.95,
              str(val), 8.6, style='arial-bold', align='center', color=ink)
    prefix = f'{unit} ' if unit else ''
    for off, (s, fill) in enumerate(((f'{prefix}with a validated abundance association', GRAY),
                                     (f'{prefix}without a validated abundance association', PURPLE))):
        yy = 97.3 + off * 11.0
        p.draw_rect((legend_x, yy - 5.8, legend_x + 6.5, yy + 0.7), color=None, fill=fill)
        size = 6.6
        if not prefix:
            s = s[0].upper() + s[1:]
        assert FONTS['arial'].text_length(s, fontsize=size) < 160, s
        label(p, legend_x + 9.6, yy, s, size)


def star(p, x, y, radius=3.5):
    coords = []
    for i in range(10):
        a, r = math.pi * i / 5, radius if i % 2 == 0 else radius * 0.40
        coords.append((x + r * math.sin(a), y - r * math.cos(a)))
    polygon(p, coords, BLACK)


def paste(p, region, source, clip):
    pix = source.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), clip=clip, alpha=False)
    p.insert_image(region, stream=pix.tobytes('png'), keep_proportion=False)


def insert_taxonomy(p, src, x0, y0, w, h):
    # Recover the existing segments; lift only the old text using each segment's original colors.
    src_bbox = fitz.Rect(68.0, 903.5, 837.0, 968.0)
    scale = 600 / 72
    pix = src.get_pixmap(matrix=fitz.Matrix(scale, scale), clip=src_bbox, alpha=False)
    strip = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
    for top, bottom in [(916.2, 928.6), (929.0, 941.2), (941.8, 954.0), (954.6, 967.1)]:
        py0 = round((top + 1.2 - src_bbox.y0) * scale)
        py1 = round((bottom - 0.65 - src_bbox.y0) * scale)
        sample = round((top + 0.5 - src_bbox.y0) * scale)
        stripe = strip.crop((0, sample, strip.width, sample + 1))
        strip.paste(stripe.resize((strip.width, py1 - py0), Image.Resampling.NEAREST), (0, py0))
    png = io.BytesIO()
    strip.save(png, 'PNG')
    p.insert_image((x0, y0, x0 + w, y0 + h), stream=png.getvalue(), keep_proportion=False)
    map_x = lambda x: x0 + (x - src_bbox.x0) * w / src_bbox.width
    map_y = lambda y: y0 + (y - src_bbox.y0) * h / src_bbox.height
    names = [
        ('Species', 909.5, []),
        ('Genus', 922.1, [(115.5, 'Actinomyces'), (170.5, 'Rothia'), (324, 'Streptococcus'),
                           (452, 'Prevotella'), (755, 'Haemophilus')]),
        ('Family', 935.0, [(129.0, 'Actinomycetaceae'), (324, 'Streptococcaceae'),
                            (449, 'Prevotellaceae'), (749, 'Pasteurellaceae')]),
        ('Order', 947.7, [(130.0, 'Actinomycetales'), (309, 'Lactobacillales'),
                           (443, 'Bacteroidales'), (748, 'Pasteurellales')]),
        ('Class', 960.7, [(131.0, 'Actinobacteria'), (292.5, 'Bacilli'), (443, 'Bacteroidia')]),
    ]
    for row, center_y, entries in names:
        yy = map_y(center_y) + 2.35
        label(p, x0 - 3.2, yy, row, 6.5, style='arial-bold', align='right')
        for xx, taxon in entries:
            label(p, map_x(xx), yy, taxon, 6.5, style='arial-italic', align='center')


def manhattan(p, source):
    label(p, 10, 133, 'b', 8, style='arial-bold')
    lx, yy = 43, 132.0
    p.draw_circle((lx + 1.4, yy - 2.4), 1.5, color=None, fill=(0.70, 0.70, 0.70))
    label(p, lx + 8.3, yy, 'Significant SNPs', 7)
    p.draw_circle((lx + 87, yy - 2.4), 1.35, color=None, fill=BLACK)
    label(p, lx + 93, yy, 'Non-significant SNPs', 7)
    star(p, lx + 184, yy - 2.1)
    label(p, lx + 190.5, yy, 'Validated SNPs', 7)
    p.draw_line((lx + 272, yy - 2.2), (lx + 283, yy - 2.2), color=(0.87, 0.0, 0.0), dashes='[2 1]', width=0.8)
    exponent(p, lx + 286, yy, 'Bonferroni threshold (P = 5.31 \u00d7 10', '\u22129', 7, suffix=')')

    src = fitz.Rect(68.0, 472.9, 837.1, 898.2)
    x0, y0, x1 = 42.5, 140.3, WIDTH - 8.0
    ht = src.height * ((x1 - x0) / src.width)
    pbox = fitz.Rect(x0, y0, x1, y0 + ht)
    paste(p, pbox, source, src)
    for n in [0, 4, 8, 12, 16, 20, 28, 36, 60]:
        yvalue = n if n <= 18 else 18 + 18 * 0.618 * (1 - math.exp(-(n - 18) / 18))
        y = pbox.y1 - yvalue / (18 * 1.618 + 0.9) * pbox.height
        p.draw_line((x0 - 2.4, y), (x0, y), width=0.6, color=BLACK)
        exponent(p, x0 - 4.6, y + 2.35, '10', '0' if n == 0 else f'\u2212{n}', 7.2, align='right')
    label(p, 13, pbox.y0 + pbox.height / 2 + 13, 'P value', 7.2, angle=90)
    insert_taxonomy(p, source, pbox.x0, pbox.y1 + 4.0, pbox.width, 42.2)
    return pbox, pbox.y1 + 46.2


def species_label(raw):
    parts = raw.split('_')
    if raw.startswith('TM7_'):
        return f'TM7 sp. OT {parts[-1]}'
    if raw.startswith('Candidatus_Saccharibacteria_'):
        return f'Ca. Saccharibacteria OT {parts[-1]}'
    if parts[1] == 'sp':
        strain = parts[-1]
        return f'{parts[0][0]}. sp. {"HOT-" if "HOT" in parts else "OT " if "oral" in parts else ""}{strain}'
    return f'{parts[0][0]}. {" ".join(parts[1:])}'


def read_s4(workbook):
    book = load_workbook(workbook, read_only=True, data_only=True)
    counts = defaultdict(Counter)
    n = 0
    for row in book['S4_SNP_MWAS'].iter_rows(min_row=6, values_only=True):
        if row[8] is True:
            species, discovery, validation = row[1], row[4], row[9]
            assert discovery * validation > 0
            counts[species]['pos' if discovery > 0 else 'neg'] += 1
            n += 1
    book.close()
    assert n == 66 and len(counts) == 34
    assert sum(c['neg'] for c in counts.values()) == 50
    assert sum(c['pos'] for c in counts.values()) == 16
    return sorted(counts.items(), key=lambda item: (-item[1].total(), item[0]))


def species_panel(p, counts, y0):
    label(p, 10, y0, 'c', 8, style='arial-bold')
    label(p, 27, y0, 'Validated SNPs by species', 7.2, style='arial-bold')
    for x, value, fill in ((367, 'Negative', BLUE), (439, 'Positive', RED)):
        p.draw_rect((x, y0 - 6.1, x + 7.0, y0 + 0.9), color=None, fill=fill)
        label(p, x + 10, y0, value, 7)
    extents = []
    for i, items in enumerate((counts[:17], counts[17:])):
        col0 = 8 + i * 256.3
        left, top, step, data_w = col0 + 99, y0 + 10.5, 7.9, 145
        bottom = top + len(items) * step
        extents.append([left, top, left + data_w, bottom])
        for tick in [0, 2, 4, 6, 8, 10]:
            x = left + tick * data_w / 10
            p.draw_line((x, bottom), (x, bottom + 2.0), color=BLACK, width=0.48)
            label(p, x, bottom + 9.0, str(tick), 6.6, align='center')
        p.draw_line((left, bottom), (left + data_w, bottom), color=BLACK, width=0.5)
        p.draw_line((left, top), (left, bottom), color=BLACK, width=0.48)
        for k, (name, vals) in enumerate(items):
            yy = top + (k + 0.5) * step
            txt = species_label(name)
            assert FONTS['arial-italic'].text_length(txt, fontsize=6.6) <= 96, txt
            label(p, left - 4, yy + 2.2, txt, 6.6, style='arial-italic', align='right')
            cum = 0
            for direction, fill in [('neg', BLUE), ('pos', RED)]:
                n = vals[direction]
                if n:
                    xa, xb = (left + j * data_w / 10 for j in [cum, cum + n])
                    p.draw_rect((xa, yy - 2.95, xb, yy + 2.95), color=None, fill=fill)
                    label(p, (xa + xb) / 2, yy + 2.0, str(n), 5.9, color=WHITE, align='center')
                    cum += n
        label(p, left + data_w / 2, bottom + 18.3, 'Number of validated SNPs', 7, align='center')
    return extents


def fig2(old, workbook, destination):
    original = fitz.open(old)
    assert original[0].get_image_info()[0]['width'] == 7200
    d = fitz.open()
    p = d.new_page(width=WIDTH, height=HEIGHT_2)
    register(p)
    funnel(p)
    label(p, 175, 14, 'd', 8, style='arial-bold')
    pie(p, 257, 56, 66, 17, 'Validated SNPs (n = 66)', 'In species', 181)
    pie(p, 427, 56, 34, 11, 'SNP-carrying species (n = 34)', '', 356)
    whole, y = manhattan(p, original[0])
    counts = read_s4(workbook)
    left, right = species_panel(p, counts, y + 18.0)
    assert left[3] + 19 < p.rect.height, (left, HEIGHT_2)
    assert math.isclose(left[2] - left[0], right[2] - right[0], abs_tol=0.01)
    assert left[1] == right[1] and left[3] == right[3]
    d.save(destination, garbage=4, deflate=True)
    original.close()
    d.close()
    return {'plot': list(whole), 'c_left': left, 'c_right': right, 'width_pt': WIDTH}


def fig3(original, destination):
    with fitz.open(original) as before, fitz.open() as out:
        old = before[0]
        factor = WIDTH / old.rect.width
        page = out.new_page(width=WIDTH, height=old.rect.height * factor)
        page.show_pdf_page(page.rect, before, 0)
        spans = [s for block in page.get_text('dict', flags=fitz.TEXTFLAGS_DICT & ~fitz.TEXT_PRESERVE_IMAGES)['blocks']
                 for line in block['lines'] for s in line['spans'] if s['size'] < 6.9]
        for s in spans:
            x0, y0, x1, y1 = s['bbox']
            page.add_redact_annot((x0 + 0.05, y0 + 0.20, x1 - 0.05, y1 - 0.20), fill=False, cross_out=False)
        page.apply_redactions(images=0, graphics=0, text=0)
        register(page)
        for s in spans:
            txt = s['text'].replace('\xa0', ' ').replace('\xad', '-')
            if txt.startswith('global fold'):
                txt = 'global fold | residues 316\u2013333 highlighted'
            overrides = {0xe04038: (0.66, 0.14, 0.11), 0xf27512: (0.60, 0.29, 0.03)}
            color = overrides.get(s['color'], tuple((s['color'] >> b & 255) / 255 for b in (16, 8, 0)))
            x, y = s['origin']
            align = 'right' if txt.endswith('lost') else 'left'
            label(page, s['bbox'][2] if align == 'right' else x, y, txt, 7, align=align, color=color)
        assert len(page.get_image_info()) == len(old.get_image_info())
        out.save(destination, garbage=4, deflate=True)
        return factor


def pack(main, fig2_pdf, fig3_pdf, output):
    with fitz.open(main) as original, fitz.open() as final:
        assert len(original) == 4
        for i in range(4):
            if i not in (1, 2):
                final.insert_pdf(original, from_page=i, to_page=i)
                continue
            with fitz.open(fig2_pdf if i == 1 else fig3_pdf) as this:
                t = this[0]
                q = final.new_page(width=original[i].rect.width, height=original[i].rect.height)
                register(q)
                label(q, 31, 32, f'Fig. {i + 1}', 14, style='arial-bold')
                xx = (q.rect.width - t.rect.width) / 2
                q.show_pdf_page(fitz.Rect(xx, 57, xx + t.rect.width, 57 + t.rect.height), this, 0)
        final.set_toc([[1, f'Fig. {i}', i] for i in range(1, 5)])
        final.save(output, garbage=4, deflate=True)
        with fitz.open(output) as verified:
            assert len(verified) == 4
            for i in (0, 3):
                assert verified[i].get_pixmap(dpi=85).samples == original[i].get_pixmap(dpi=85).samples


def render_png(src, dest, dpi):
    with fitz.open(src) as pdf:
        pdf[0].get_pixmap(dpi=dpi, alpha=False).save(dest)


def main(root, workbook, out):
    out.mkdir(exist_ok=True)
    new2, new3 = out / 'Fig2.pdf', out / 'Fig3.pdf'
    qa = fig2(root / 'Fig2/Fig2_combined.pdf', workbook, new2)
    qa['Fig3_scale'] = fig3(root / 'Fig3/Fig3_600dpi.pdf', new3)
    pack(root / 'Main_Figures_Combined.pdf', new2, new3, out / 'Main_Figures_Combined.pdf')
    for i, dest in [(2, new2), (3, new3)]:
        render_png(dest, out / f'Fig{i}_600dpi.png', 600)
        render_png(dest, out / f'Fig{i}_review.png', 144)
    (out / 'layout_check.json').write_text(json.dumps(qa, indent=2), encoding='ascii')
    print('Exported 183 mm wide vector labels and four A4 review pages.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    for n in ('root', 'workbook', 'out'):
        ap.add_argument(n, type=Path)
    main(**vars(ap.parse_args()))
