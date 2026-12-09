"""Оцифровка семейства анодных характеристик из скана даташита GE 12AX7 (ET-T509B, стр. 3).

Метод: бинаризация, морфологическое раскрытие 3x3 (убирает тонкую сетку графика и надписи,
оставляет толстые линии кривых), затем трассировка каждой кривой по строкам снизу вверх.
Калибровка осей ЗАВИСИТ ОТ КОНКРЕТНОГО СКАНА (1531x1944 пикселей): координаты рамки найдены по линиям
сетки (рамка слева x=372, справа x=1240.5, ось 0 мА y=823.5, 3.5 мА y=211.5).
Для другого скана калибровку и стартовые точки нужно подобрать заново.

Запуск: python validation/tools/digitize_plate_chars.py <скан_стр3.jpg> <выход.csv>
Требуется: numpy, scipy, pillow.
"""
import sys

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

XL, XR, YB, YT = 372.0, 1240.5, 823.5, 211.5     
VMAX, IMAX = 500.0, 3.5
X0, X1 = 365, 1247                               
Y_START, Y_TOP = 812, 214                        
VG = [0, -0.5, -1.0, -1.5, -2.0, -2.5, -3.0, -3.5, -4.0, -4.5, -5.0]
SEED_X = [374, 390, 463, 545, 630, 708, 788, 871, 937, 1015, 1090]   
CHECK = [(-1.0, 100.0, 0.5), (-2.0, 250.0, 1.2)]  


def runs_in_row(o, row, x0, x1, minlen=2):
    r = o[row, x0:x1]
    out, s = [], None
    for i, v in enumerate(r):
        if v and s is None:
            s = i
        if (not v) and s is not None:
            if i - s >= minlen:
                out.append((s + x0 + (i - s - 1) / 2.0, i - s))
            s = None
    if s is not None and len(r) - s >= minlen:
        out.append((s + x0 + (len(r) - s - 1) / 2.0, len(r) - s))
    return out


def track(o, seed_x, seed_y, y_top, maxgap=14, maxw=14):
    pts, gap, y = [(seed_y, float(seed_x))], 0, seed_y - 1
    while y >= y_top:
        recent = pts[-12:]
        if len(recent) >= 4:
            slope = np.polyfit([p[0] for p in recent], [p[1] for p in recent], 1)[0]
        else:
            slope = -0.8
        ly, lx = pts[-1]
        pred = lx + slope * (y - ly)
        win = 4 + 1.0 * (gap + 1)
        cand = [(c, w) for c, w in runs_in_row(o, y, X0, X1) if abs(c - pred) <= win and w <= maxw]
        if cand:
            c, _ = min(cand, key=lambda t: abs(t[0] - pred))
            pts.append((y, c))
            gap = 0
        else:
            gap += 1
            if gap > maxgap:
                break
        y -= 1
    return pts


def main(img_path, out_csv):
    a = np.array(Image.open(img_path).convert("L"))
    o = ndi.binary_opening(a < 128, structure=np.ones((3, 3), bool))
    data = {}
    for g, sx in zip(VG, SEED_X):
        p = track(o, sx, Y_START, Y_TOP)
        ys = np.array([q[0] for q in p], float)
        xs = np.array([q[1] for q in p], float)
        V = (xs - XL) / (XR - XL) * VMAX
        I = (YB - ys) / (YB - YT) * IMAX
        k = 9
        Is = np.array([np.median(I[max(0, i - k // 2):i + k // 2 + 1]) for i in range(len(I))])
        Vs = np.array([np.median(V[max(0, i - k // 2):i + k // 2 + 1]) for i in range(len(V))])
        order = np.argsort(Vs)
        data[g] = (Vs[order], Is[order])

    with open(out_csv, "w", encoding="utf-8") as f:
        f.write("vg_V,va_V,ia_A\n")
        for g in VG:
            Vs, Is = data[g]
            for v in np.arange(np.ceil(Vs.min() / 10) * 10, np.floor(Vs.max() / 10) * 10 + 1e-9, 10.0):
                f.write("%g,%g,%.4e\n" % (g, v, np.interp(v, Vs, Is) * 1e-3))

    print("Проверка по точкам даташита:")
    for g, v, ia in CHECK:
        Vs, Is = data[g]
        got = float(np.interp(v, Vs, Is))
        print("  Vg=%g Va=%g: оцифровано %.3f мА, даташит %.2f мА, отклонение %+.1f%%" % (g, v, got, ia, (got / ia - 1) * 100))
    print("Записано:", out_csv)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
