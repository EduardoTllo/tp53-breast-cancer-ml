"""Colors and export of the figures: 180 mm wide, 300 dpi, text of 8 pt."""
import matplotlib.pyplot as plt
from PIL import Image

from tp53_ml.data import FIGURES

WIDTH = 180 / 25.4  # inches
INK, MUTED, GRID = "#2B2B2B", "#5E5E5E", "#DDDDDD"
FILL = {"cptac_gdc_2025": "#B7D3EC", "smc_2018": "#DCC5E4"}
EDGE = {"cptac_gdc_2025": "#6E9CC6", "smc_2018": "#A07DAF"}
MUTATED, WILD_TYPE = "#E45756", "#4C78A8"

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.edgecolor": "#9A9A9A", "axes.linewidth": 0.6, "xtick.color": MUTED, "ytick.color": MUTED,
})


def clean(ax, sides=("top", "right")):
    ax.spines[list(sides)].set_visible(False)
    ax.set_axisbelow(True)


def render(fig, name, bbox_inches="tight"):
    """Draw at 600 dpi."""
    path = FIGURES / f"{name}.png"
    fig.savefig(path, dpi=600, bbox_inches=bbox_inches, pad_inches=0.04, facecolor="white")
    with Image.open(path) as image:
        return image.convert("RGB")


def export(image, number):
    """Save at 180 mm and 300 dpi."""
    width = round(WIDTH * 300)
    image = image.resize((width, round(image.size[1] * width / image.size[0])), Image.LANCZOS)
    image.save(FIGURES / f"Figure{number}.png", dpi=(300, 300), optimize=True)


def save(fig, number, bbox_inches="tight"):
    export(render(fig, f"Figure{number}", bbox_inches), number)
