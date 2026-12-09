"""Оцифровка "Average transfer characteristics" из скана даташита GE 12AX7 (ET-T509B, стр. 3, нижний график).

Метод: бинаризация, раскрытие 3x3 (убирает сетку графика и надписи), затем трассировка каждой кривой ВДОЛЬ
линии (шаг 2 пикселя, поиск центра чернил поперёк направления кривой), потому что у отсечки кривые почти
горизонтальны и построчная трассировка не годится. Калибровка осей относится к конкретному скану 1531x1944.

Запуск: python validation/tools/digitize_transfer_chars.py <скан_стр3.jpg> <выход.csv>
Требуется: numpy, scipy, pillow.
"""
import sys

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

XL, XR, YB, YT = 319.5, 1188.0, 1678.8, 1067.8     
VG_MIN, VG_MAX, IMAX = -5.0, 0.0, 3.5
BOUNDS = (322, 1186, 1068, 1700)                    
SEED_Y = 1650
SEED_X = [581.5, 686.5, 776.0, 871.5, 962.0, 1051.5]  
EB = [300, 250, 200, 150, 100, 50]                     
CHECK = [(250, -2.0, 1.2), (100, -1.0, 0.5)]           


def ink_cluster(o, p, n, half=8, maxw=14):
    ts = np.arange(-half, half + 1)
    xs = np.rint(p[0] + ts * n[0]).astype(int)
    ys = np.rint(p[1] + ts * n[1]).astype(int)
    ok = (xs >= 0) & (xs < o.shape[1]) & (ys >= 0) & (ys < o.shape[0])
    v = np.zeros(len(ts), bool)
    v[ok] = o[ys[ok], xs[ok]]
    clusters, s = [], None
    for i, val in enumerate(v):
        if val and s is None:
            s = i
        if (not val) and s is not None:
            clusters.append((s, i - 1))
            s = None
    if s is not None:
        clusters.append((s, len(v) - 1))
    clusters = [(a, b) for a, b in clusters if (b - a + 1) <= maxw]
    if not clusters:
        return None
    c = min(clusters, key=lambda ab: abs((ab[0] + ab[1]) / 2.0 - half))
    return ts[0] + (c[0] + c[1]) / 2.0


def trace(o, p0, d0, bounds, step=2.0, maxgap=12, maxsteps=4000):
    x0, x1, y0, y1 = bounds
    p, d = np.array(p0, float), np.array(d0, float)
    d /= np.linalg.norm(d)
    pts, gap = [tuple(p)], 0
    for _ in range(maxsteps):
        q = p + step * d
        if not (x0 <= q[0] <= x1 and y0 <= q[1] <= y1):
            break
        n = np.array([-d[1], d[0]])
        c = ink_cluster(o, q, n)
        if c is None:
            gap += 1
            if gap > maxgap:
                break
            p = q
        else:
            gap = 0
            p = q + c * n
            pts.append(tuple(p))
        if len(pts) >= 6:
            v = np.array(pts[-1]) - np.array(pts[-6])
            nv = np.linalg.norm(v)
            if nv > 0:
                d = 0.5 * d + 0.5 * v / nv
                d /= np.linalg.norm(d)
    return pts


def main(img_path, out_csv):
    a = np.array(Image.open(img_path).convert("L"))
    o = ndi.binary_opening(a < 128, structure=np.ones((3, 3), bool))
    data = {}
    for e, sx in zip(EB, SEED_X):
        fw = trace(o, (sx, SEED_Y), (0.93, -0.37), BOUNDS)
        bw = trace(o, (sx, SEED_Y), (-0.93, 0.37), BOUNDS)
        pts = bw[::-1] + fw[1:]
        xs = np.array([p[0] for p in pts])
        ys = np.array([p[1] for p in pts])
        V = VG_MIN + (xs - XL) / (XR - XL) * (VG_MAX - VG_MIN)
        I = (YB - ys) / (YB - YT) * IMAX
        order = np.argsort(V)
        V, I = V[order], I[order]
        k = 9
        Is = np.array([np.median(I[max(0, i - k // 2):i + k // 2 + 1]) for i in range(len(I))])
        Vs = np.array([np.median(V[max(0, i - k // 2):i + k // 2 + 1]) for i in range(len(V))])
        data[e] = (Vs, np.clip(Is, 0.0, None))

    with open(out_csv, "w", encoding="utf-8") as f:
        f.write("vg_V,va_V,ia_A\n")
        for e in EB:
            Vs, Is = data[e]
            for v in np.arange(np.ceil(Vs.min() * 10) / 10, np.floor(Vs.max() * 10) / 10 + 1e-9, 0.1):
                f.write("%.1f,%d,%.4e\n" % (v, e, np.interp(v, Vs, Is) * 1e-3))

    print("Проверка по точкам даташита:")
    for e, g, ia in CHECK:
        Vs, Is = data[e]
        got = float(np.interp(g, Vs, Is))
        print("  Eb=%g Vg=%g: оцифровано %.3f мА, даташит %.2f мА, отклонение %+.1f%%" % (e, g, got, ia, (got / ia - 1) * 100))
    print("Записано:", out_csv)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
