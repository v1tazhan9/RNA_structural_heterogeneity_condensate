# plot stacked bar plots for IF data

import os

import numpy as np
import matplotlib.pyplot as plt

# Output is written next to this script, not into the current directory
script_dir = os.path.dirname(os.path.abspath(__file__))
out_pdf = os.path.join(script_dir, "IF results.pdf")

# lists of % of G1, G2, and ana/meta
ed80 = [38/109, 54/109, 17/109]
ed82 = [20/39, 15/39, 4/39]
ed644 = [78/150, 50/150, 22/150]
ed674 = [44/66, 19/66, 3/66]
wt = [36/61, 23/61, 2/61]

all_data = {
	"G1": np.array([38/109, 20/39, 36/61, 78/150, 44/66]),
	"G2": np.array([54/109, 15/39, 23/61, 50/150, 19/66]),
	"M/A": np.array([17/109, 4/39, 2/61, 22/150, 3/66])
}

names = ("ed80", "ed82", "wt", "ed644", "ed674")

width = 0.5

bottom = np.zeros(5)

fig, ax = plt.subplots()

colors = ['#a50f15', '#fb6a4a', '#fee5d9']
ind = 0
for boolean, data in all_data.items():
	p = ax.bar(names, data, width, label=boolean, bottom=bottom, color=colors[ind], edgecolor='k')
	bottom += data
	ind += 1

plt.ylabel('fraction of nuclei', fontsize=20)
plt.ylim([0, 1])
ax.set_box_aspect(1)
plt.tight_layout()

#plt.show()
plt.savefig(out_pdf, bbox_inches='tight')
print(f"Saved: {out_pdf}")