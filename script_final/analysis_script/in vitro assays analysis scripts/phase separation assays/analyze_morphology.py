# analyze blob morphology

import numpy as np
import matplotlib.pyplot as plt
import os
from matplotlib.lines import Line2D
import csv


#os.chdir('2uM_50nM/2023-07-27/output4')
#os.chdir('5uM_1nM/2023-07-18/output4')
#os.chdir('5uM_10nM/output4')
#os.chdir('1uM_10nM_correct/2023-07-21/output4')
#os.chdir('2uM_5p2nM/output4')
os.chdir('1uM_50nM/2023-07-27/output4')

files = os.listdir('.')
files = [file for file in files if '.csv' in file]

# storage
ed80_area = []
ed80_perim = []
ed80_circ = []

ed82_area = []
ed82_perim = []
ed82_circ = []

ed118_area = []
ed118_perim = []
ed118_circ = []

ed644_area = []
ed644_perim = []
ed644_circ = []

ed674_area = []
ed674_perim = []
ed674_circ = []

ed678_area = []
ed678_perim = []
ed678_circ = []

wt_area = []
wt_perim = []
wt_circ = []

for file in files:

	ind = 0
	with open(file, encoding='utf-8-sig') as f:
		cur = csv.reader(f)
		for row in cur:
			ind += 1
			if ind > 1:
				if 'ed80' in file:
					ed80_area.append(float(row[1]))
					ed80_perim.append(float(row[2]))
					ed80_circ.append(float(row[3]))
				elif 'ed82' in file:
					ed82_area.append(float(row[1]))
					ed82_perim.append(float(row[2]))
					ed82_circ.append(float(row[3]))
				elif 'ed118' in file:
					ed118_area.append(float(row[1]))
					ed118_perim.append(float(row[2]))
					ed118_circ.append(float(row[3]))
				elif 'ed644' in file:
					ed644_area.append(float(row[1]))
					ed644_perim.append(float(row[2]))
					ed644_circ.append(float(row[3]))
				elif 'ed674' in file:
					ed674_area.append(float(row[1]))
					ed674_perim.append(float(row[2]))
					ed674_circ.append(float(row[3]))
				elif 'ed678' in file:
					ed678_area.append(float(row[1]))
					ed678_perim.append(float(row[2]))
					ed678_circ.append(float(row[3]))
				elif 'wt' in file:
					wt_area.append(float(row[1]))
					wt_perim.append(float(row[2]))
					wt_circ.append(float(row[3]))

# make plots for each mutant
os.chdir('../output3')


my_colors = ['black', '#e5f5e0', '#a1d99b', '#31a354', '#cbc9e2', '#756bb1', '#54278f']
areas = [wt_area, ed118_area, ed82_area, ed80_area, ed644_area, ed674_area, ed678_area]
circs = [wt_circ, ed118_circ, ed82_circ, ed80_circ, ed644_circ, ed674_circ, ed678_circ]

fig, ax = plt.subplots()
for i, cur_area in enumerate(areas):

	cur_circ = circs[i]

	#fig, ax = plt.subplots()
	plt.scatter(cur_area, cur_circ, edgecolor='k', c=my_colors[i], s=100, alpha=1, linewidth=2)
	'''
	plt.xlabel(r'area ' + '$(\mu m^2)$', fontsize=20)
	#plt.xlabel('radius (' + '$\mu$' + 'm)', fontsize=20)
	plt.ylabel('circularity', fontsize=20)
	ax.set_box_aspect(1)
	plt.tight_layout()
	plt.show()
	'''



plt.legend(['wt', 'ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678'])
plt.xlabel(r'area ' + '$(\mu m^2)$', fontsize=20)
plt.ylabel('circularity', fontsize=20)
#ax.set_xscale('log')
plt.xlim([0, 40])
ax.set_box_aspect(1)
plt.tight_layout()
#plt.show()
plt.savefig('area vs circularity, 1uM 50nM.pdf', bbox_inches='tight')




















