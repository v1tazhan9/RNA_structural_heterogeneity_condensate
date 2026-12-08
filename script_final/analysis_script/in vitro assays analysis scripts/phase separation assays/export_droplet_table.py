# Export a per-droplet data table using the same logic as phase_diagrams.py:
#   - droplet areas + centroids from output1/*_areas-centroids.csv (post-watershed)
#   - protein / RNA dense-phase mean intensities from output2, matched by nearest centroid
#   - RNA intensity divided by per-construct labeling efficiency (as in phase_diagrams.py)
#   - flag the 50 largest droplets per construct per condition (pooled over images),
#     i.e. the droplets averaged into each phase-diagram point
# Circularity comes from output4/*_morphology.csv. Those files have no centroids and come
# from a separate segmentation (row counts differ for many images), so rows are matched to
# droplets by an order-preserving alignment on area. Unmatched droplets get blank circularity.
#
# usage: python export_droplet_table.py <data_root> <out.csv>
#   data_root = folder containing 1uM_50nM/, 2uM_50nM/, 1uM_10nM_correct/, 5uM_10nM/

import csv
import os
import sys

import numpy as np

FOLDERS = [
	('1uM_50nM/2023-07-27', 1, 50),
	('2uM_50nM/2023-07-27', 2, 50),
	('1uM_10nM_correct/2023-07-21', 1, 10),
	('5uM_10nM', 5, 10),
]
# construct -> (label used in phase diagram legend, RNA labeling efficiency)
CONSTRUCTS = {
	'ed80': ('L1', 0.46), 'ed82': ('L2', 0.46), 'ed118': ('L3', 0.46), 'wt': ('WT', 0.48),
	'ed644': ('H1', 0.50), 'ed674': ('H2', 0.46), 'ed678': ('H3', 0.47),
}
TOP_N = 50
AREA_RTOL = 0.05   # relative area tolerance for morphology matching
AREA_ATOL = 0.02   # absolute area tolerance (um^2)


def read_rows(path):
	with open(path, encoding='utf-8-sig') as f:
		return [r for r in csv.reader(f)][1:]


def construct_of(name):
	# same precedence as phase_diagrams.py ('wt' checked last)
	for c in ['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt']:
		if c in name:
			return c
	return None


def nearest(x, y, x1, y1, vals):
	d = np.hypot(x1[None, :] - x[:, None], y1[None, :] - y[:, None])
	return vals[np.argmin(d, axis=1)]


def align_by_area(a, b):
	"""Order-preserving alignment of area lists a (droplets) and b (morphology).
	Returns index into b for each element of a, or -1."""
	n, m = len(a), len(b)
	ok = np.abs(a[:, None] - b[None, :]) <= np.maximum(AREA_ATOL, AREA_RTOL * a[:, None])
	exact = np.isclose(a[:, None], b[None, :], atol=1e-9)
	score = ok * 1.0 + exact * 1.0
	dp = np.zeros((n + 1, m + 1))
	for i in range(1, n + 1):
		for j in range(1, m + 1):
			best = max(dp[i - 1, j], dp[i, j - 1])
			if ok[i - 1, j - 1]:
				best = max(best, dp[i - 1, j - 1] + score[i - 1, j - 1])
			dp[i, j] = best
	out = -np.ones(n, dtype=int)
	i, j = n, m
	while i > 0 and j > 0:
		if ok[i - 1, j - 1] and dp[i, j] == dp[i - 1, j - 1] + score[i - 1, j - 1]:
			out[i - 1] = j - 1
			i -= 1
			j -= 1
		elif dp[i, j] == dp[i - 1, j]:
			i -= 1
		else:
			j -= 1
	return out


def main(root, out_path):
	rows = []
	for folder, whi3_uM, cln3_nM in FOLDERS:
		d1 = os.path.join(root, folder, 'output1')
		files = sorted(f for f in os.listdir(d1)
		               if f.endswith('.csv') and 'areas-centroids' in f and not f.startswith('._'))
		cond_rows = []
		for f in files:
			image = f.split('_')[0]
			c = construct_of(image)
			label, eff = CONSTRUCTS[c]

			a = np.array([[float(v) for v in r[1:4]] for r in read_rows(os.path.join(d1, f))])
			area, x, y = a[:, 0], a[:, 1], a[:, 2]

			intens = {}
			for t in ['protein', 'RNA']:
				p = os.path.join(root, folder, 'output2', image + '_binary-centroids_' + t + '_intensities.csv')
				b = np.array([[float(v) for v in r[1:4]] for r in read_rows(p)])
				vals = b[:, 0] / eff if t == 'RNA' else b[:, 0]
				intens[t] = nearest(x, y, b[:, 1], b[:, 2], vals)

			mp = os.path.join(root, folder, 'output4', image + '_morphology.csv')
			morph = np.array([[float(v) for v in r[1:4]] for r in read_rows(mp)])
			idx = align_by_area(area, morph[:, 0])

			for k in range(len(area)):
				circ = morph[idx[k], 2] if idx[k] >= 0 else None
				cond_rows.append({
					'condition': f'{whi3_uM}uM Whi3 + {cln3_nM}nM CLN3',
					'Whi3_uM': whi3_uM, 'CLN3_nM': cln3_nM,
					'construct': c, 'construct_label': label,
					'image': image, 'droplet_id': k + 1,
					'area_um2': area[k],
					'radius_um': np.sqrt(area[k] / np.pi),
					'protein_intensity': round(float(intens['protein'][k]), 3),
					'rna_intensity': round(float(intens['RNA'][k]), 3),
					'circularity': circ,
					'in_phase_diagram_top50': False,
				})

		# top-50 largest radii per construct (pooled images), same cutoff rule as phase_diagrams.py
		for c in CONSTRUCTS:
			sub = [r for r in cond_rows if r['construct'] == c]
			radii = np.array([r['radius_um'] for r in sub])
			cutoff = 0
			for rc in np.sort(radii):
				if np.sum(radii > rc) <= TOP_N:
					cutoff = rc
					break
			for r in sub:
				r['in_phase_diagram_top50'] = bool(r['radius_um'] > cutoff)
		rows.extend(cond_rows)

	for r in rows:
		r['radius_um'] = round(float(r['radius_um']), 4)
	with open(out_path, 'w', newline='') as f:
		w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
		w.writeheader()
		w.writerows(rows)

	n = len(rows)
	nc = sum(r['circularity'] is not None for r in rows)
	print(f'{n} droplets written to {out_path}; circularity matched for {nc} ({100 * nc / n:.1f}%)')
	for c in CONSTRUCTS:
		sub = [r for r in rows if r['construct'] == c]
		m = sum(r['circularity'] is not None for r in sub)
		print(f'  {c:6s} {len(sub):5d} droplets, {100 * m / len(sub):5.1f}% with circularity')


if __name__ == '__main__':
	main(sys.argv[1], sys.argv[2])
