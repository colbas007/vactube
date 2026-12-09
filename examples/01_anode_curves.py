from pathlib import Path

import numpy as np

import vactube as vt
from vactube.plotting import anode_curves, plot_anode_curves

cfg = vt.load_tube(Path(__file__).parent.parent / "configs" / "tubes" / "12ax7.yaml")
dev = vt.Device(cfg)

va = np.linspace(0, 400, 200)
curves = anode_curves(dev, va, vg_list=[0, -1, -2, -3])

import matplotlib.pyplot as plt
plot_anode_curves(curves, va)
plt.title(cfg.name)
plt.show()
