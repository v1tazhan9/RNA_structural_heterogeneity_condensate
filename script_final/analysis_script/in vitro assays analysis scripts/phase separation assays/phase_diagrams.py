# process .csv files from output2

import os
import numpy as np
import matplotlib.pyplot as plt
import csv
import math
from scipy.optimize import curve_fit, differential_evolution
from scipy import stats
from matplotlib.lines import Line2D
import matplotlib


my_colors = ['#31a354', '#a1d99b', '#e5f5e0', 'black', '#cbc9e2', '#756bb1', '#54278f']

folders = ['1uM_50nM/2023-07-27', '2uM_50nM/2023-07-27', '1uM_10nM_correct/2023-07-21', '5uM_10nM']
#folders = ['2uM_50nM/2023-07-27']#, '1uM_10nM_correct/2023-07-21']#, '5uM_10nM']

# store mean and sd intensities across all init conditions
ed80_pro_mean = []
ed80_pro_sd = []
ed80_rna_mean = []
ed80_rna_sd = []

ed82_pro_mean = []
ed82_pro_sd = []
ed82_rna_mean = []
ed82_rna_sd = []

ed118_pro_mean = []
ed118_pro_sd = []
ed118_rna_mean = []
ed118_rna_sd = []

ed644_pro_mean = []
ed644_pro_sd = []
ed644_rna_mean = []
ed644_rna_sd = []

ed674_pro_mean = []
ed674_pro_sd = []
ed674_rna_mean = []
ed674_rna_sd = []

ed678_pro_mean = []
ed678_pro_sd = []
ed678_rna_mean = []
ed678_rna_sd = []

wt_pro_mean = []
wt_pro_sd = []
wt_rna_mean = []
wt_rna_sd = []

for folder in folders:

	# store data from the 5 replicates for each initial condition
	ed80_pro = []
	ed80_rna = []
	ed80_radius = []

	ed82_pro = []
	ed82_rna = []
	ed82_radius = []

	ed118_pro = []
	ed118_rna = []
	ed118_radius = []

	ed644_pro = []
	ed644_rna = []
	ed644_radius = []

	ed674_pro = []
	ed674_rna = []
	ed674_radius = []

	ed678_pro = []
	ed678_rna = []
	ed678_radius = []

	wt_pro = []
	wt_rna = []
	wt_radius = []

	os.chdir(folder + '/output1')

	# open areas + centroids data
	files = os.listdir('.')
	files = [file for file in files if '.csv' in file]
	files = [file for file in files if 'areas-centroids' in file]

	for file in files:

		ind = 0
		area = []
		x = []
		y = []
		with open(file, encoding='utf-8-sig') as f:
			cur = csv.reader(f)
			for row in cur:
				ind += 1
				if ind > 1:
					area.append(float(row[1]))
					x.append(float(row[2]))
					y.append(float(row[3]))

		# open protein or RNA intensities + centroids data
		os.chdir('../output2')

		types = ['protein', 'RNA']

		for mytype in types:
			filename = file.split('_')[0] + '_binary-centroids_' + mytype + '_intensities.csv'

			ind = 0
			intensity = []
			x1 = []
			y1 = []
			with open(filename, encoding='utf-8-sig') as f:
				cur = csv.reader(f)
				for row in cur:
					ind += 1
					if ind > 1:
						if 'RNA' in filename:
							if ('ed80' in filename) | ('ed82' in filename) | ('ed118' in filename) | ('ed674' in filename):
								intensity.append(float(row[1])/0.46)
							elif ('ed644' in filename):
								intensity.append(float(row[1])/0.5)
							elif ('ed678' in filename):
								intensity.append(float(row[1])/0.47)
							elif ('wt' in filename):
								intensity.append(float(row[1])/0.48)
						else:
							intensity.append(float(row[1]))
						x1.append(float(row[2]))
						y1.append(float(row[3]))

			# match rows of each according to their x,y coordinates
			intensity_ordered = []
			for i, x_cur in enumerate(x):
				distances = []
				for j, x1_cur in enumerate(x1):
					cur_dist = math.hypot(x1_cur-x_cur, y1[j]-y[i])
					distances.append(cur_dist)
				ind = np.argmin(distances)
				intensity_ordered.append(intensity[ind])

			# convert area to radius
			area = np.array(area)
			radius = np.sqrt(area/np.pi)


			# save all to get top 50 points of all images aggregated
			if ('ed80' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed80_pro.append(cur_int)
					ed80_radius.append(cur_radius)
			elif ('ed80' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed80_rna.append(cur_int)

			elif ('ed82' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed82_pro.append(cur_int)
					ed82_radius.append(cur_radius)
			elif ('ed82' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed82_rna.append(cur_int)

			elif ('ed118' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed118_pro.append(cur_int)
					ed118_radius.append(cur_radius)
			elif ('ed118' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed118_rna.append(cur_int)

			elif ('ed644' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed644_pro.append(cur_int)
					ed644_radius.append(cur_radius)
			elif ('ed644' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed644_rna.append(cur_int)

			elif ('ed674' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed674_pro.append(cur_int)
					ed674_radius.append(cur_radius)
			elif ('ed674' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed674_rna.append(cur_int)

			elif ('ed678' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					ed678_pro.append(cur_int)
					ed678_radius.append(cur_radius)
			elif ('ed678' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					ed678_rna.append(cur_int)

			elif ('wt' in filename) and (mytype == 'protein'):
				for i, cur_int in enumerate(intensity_ordered):
					cur_radius = radius[i]
					wt_pro.append(cur_int)
					wt_radius.append(cur_radius)
			elif ('wt' in filename) and (mytype == 'RNA'):
				for cur_int in intensity_ordered:
					wt_rna.append(cur_int)


			# top 50 points of each image

			'''
			# mark n points corresponding to the largest radii
			count = 50
			my_radius = 0
			for radius_cutoff in radius_sorted:
				if sum(radius_sorted > radius_cutoff) <= count:
					my_radius = radius_cutoff
					break
			radius = np.array(radius)
			intensity_ordered = np.array(intensity_ordered)

			# store data
			if ('ed80' in filename) and mytype == 'protein':
				ed80_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed80' in filename) and mytype == 'RNA':
				ed80_rna.append(intensity_ordered[radius > my_radius])
			elif ('ed82' in filename) and mytype == 'protein':
				ed82_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed82' in filename) and mytype == 'RNA':
				ed82_rna.append(intensity_ordered[radius > my_radius])
			elif ('ed118' in filename) and mytype == 'protein':
				ed118_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed118' in filename) and mytype == 'RNA':
				ed118_rna.append(intensity_ordered[radius > my_radius])
			elif ('ed644' in filename) and mytype == 'protein':
				ed644_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed644' in filename) and mytype == 'RNA':
				ed644_rna.append(intensity_ordered[radius > my_radius])
			elif ('ed674' in filename) and mytype == 'protein':
				ed674_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed674' in filename) and mytype == 'RNA':
				ed674_rna.append(intensity_ordered[radius > my_radius])
			elif ('ed678' in filename) and mytype == 'protein':
				ed678_pro.append(intensity_ordered[radius > my_radius])
			elif ('ed678' in filename) and mytype == 'RNA':
				ed678_rna.append(intensity_ordered[radius > my_radius])
			elif ('wt' in filename) and mytype == 'protein':
				wt_pro.append(intensity_ordered[radius > my_radius])
			elif ('wt' in filename) and mytype == 'RNA':
				wt_rna.append(intensity_ordered[radius > my_radius])
			'''




		os.chdir('../output1')







	# mark n points corresponding to the largest radii for aggregated data
	all_pro = [ed80_pro, ed82_pro, ed118_pro, ed644_pro, ed674_pro, ed678_pro, wt_pro]
	all_rna = [ed80_rna, ed82_rna, ed118_rna, ed644_rna, ed674_rna, ed678_rna, wt_rna]
	all_radii = [ed80_radius, ed82_radius, ed118_radius, ed644_radius, ed674_radius, ed678_radius, wt_radius]

	for i, cur_pro in enumerate(all_pro):

		cur_pro = np.array(cur_pro)
		cur_rna = np.array(all_rna[i])
		cur_radii = np.array(all_radii[i])

		print(len(cur_pro))
		print(len(cur_rna))
		print(len(cur_radii))



		# sort both by ascending order in radius
		radius_sorted = sorted(cur_radii)

		# mark n points corresponding to the largest radii
		count = 50
		my_radius = 0
		for radius_cutoff in radius_sorted:
			if sum(radius_sorted > radius_cutoff) <= count:
				my_radius = radius_cutoff
				break

		'''
		# plot protein
		fig, ax = plt.subplots()
		plt.scatter(cur_radii, cur_pro, edgecolor='k', c=my_colors[i], alpha=0.4)
		plt.plot(cur_radii[cur_radii > my_radius], cur_pro[cur_radii > my_radius], 'kx', markersize=10, markeredgewidth=3)
		plt.xlabel('radius (' + '$\mu$' + 'm)', fontsize=20)
		plt.ylabel('Whi3 fluo. int. (a.u.)', fontsize=20)
		ax.set_box_aspect(1)
		plt.tight_layout()
		plt.show()

		# plot RNA
		fig, ax = plt.subplots()
		plt.scatter(cur_radii, cur_rna, edgecolor='k', c=my_colors[i], alpha=0.4)
		plt.plot(cur_radii[cur_radii > my_radius], cur_rna[cur_radii > my_radius], 'kx', markersize=10, markeredgewidth=3)
		plt.xlabel('radius (' + '$\mu$' + 'm)', fontsize=20)
		plt.ylabel('CLN3 fluo. int. (a.u.)', fontsize=20)
		ax.set_box_aspect(1)
		plt.tight_layout()
		plt.show()
		'''

		# save the data
		if i == 0:
			ed80_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed80_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed80_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed80_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 1:
			ed82_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed82_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed82_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed82_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 2:
			ed118_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed118_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed118_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed118_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 3:
			ed644_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed644_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed644_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed644_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 4:
			ed674_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed674_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed674_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed674_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 5:
			ed678_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			ed678_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			ed678_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			ed678_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))
		elif i == 6:
			wt_pro_mean.append(np.mean(cur_pro[cur_radii > my_radius]))
			wt_pro_sd.append(np.std(cur_pro[cur_radii > my_radius], ddof=1))
			wt_rna_mean.append(np.mean(cur_rna[cur_radii > my_radius]))
			wt_rna_sd.append(np.std(cur_rna[cur_radii > my_radius], ddof=1))





	'''
	# calculate statistics for further use
	ed80_pro2 = []
	for vals in ed80_pro:
		for val in vals:
			ed80_pro2.append(val)
	ed80_rna2 = []
	for vals in ed80_rna:
		for val in vals:
			ed80_rna2.append(val)

	ed82_pro2 = []
	for vals in ed82_pro:
		for val in vals:
			ed82_pro2.append(val)
	ed82_rna2 = []
	for vals in ed82_rna:
		for val in vals:
			ed82_rna2.append(val)

	ed118_pro2 = []
	for vals in ed118_pro:
		for val in vals:
			ed118_pro2.append(val)
	ed118_rna2 = []
	for vals in ed118_rna:
		for val in vals:
			ed118_rna2.append(val)

	ed644_pro2 = []
	for vals in ed644_pro:
		for val in vals:
			ed644_pro2.append(val)
	ed644_rna2 = []
	for vals in ed644_rna:
		for val in vals:
			ed644_rna2.append(val)

	ed674_pro2 = []
	for vals in ed674_pro:
		for val in vals:
			ed674_pro2.append(val)
	ed674_rna2 = []
	for vals in ed674_rna:
		for val in vals:
			ed674_rna2.append(val)

	ed678_pro2 = []
	for vals in ed678_pro:
		for val in vals:
			ed678_pro2.append(val)
	ed678_rna2 = []
	for vals in ed678_rna:
		for val in vals:
			ed678_rna2.append(val)

	wt_pro2 = []
	for vals in wt_pro:
		for val in vals:
			wt_pro2.append(val)
	wt_rna2 = []
	for vals in wt_rna:
		for val in vals:
			wt_rna2.append(val)
	'''

	'''
	ed80_pro_mean.append(np.mean(ed80_pro2))
	ed80_pro_sd.append(np.std(ed80_pro2))
	ed82_pro_mean.append(np.mean(ed82_pro2))
	ed82_pro_sd.append(np.std(ed82_pro2))
	ed118_pro_mean.append(np.mean(ed118_pro2))
	ed118_pro_sd.append(np.std(ed118_pro2))
	ed644_pro_mean.append(np.mean(ed644_pro2))
	ed644_pro_sd.append(np.std(ed644_pro2))
	ed674_pro_mean.append(np.mean(ed674_pro2))
	ed674_pro_sd.append(np.std(ed674_pro2))
	ed678_pro_mean.append(np.mean(ed678_pro2))
	ed678_pro_sd.append(np.std(ed678_pro2))
	wt_pro_mean.append(np.mean(wt_pro2))
	wt_pro_sd.append(np.std(wt_pro2))

	ed80_rna_mean.append(np.mean(ed80_rna2))
	ed80_rna_sd.append(np.std(ed80_rna2))
	ed82_rna_mean.append(np.mean(ed82_rna2))
	ed82_rna_sd.append(np.std(ed82_rna2))
	ed118_rna_mean.append(np.mean(ed118_rna2))
	ed118_rna_sd.append(np.std(ed118_rna2))
	ed644_rna_mean.append(np.mean(ed644_rna2))
	ed644_rna_sd.append(np.std(ed644_rna2))
	ed674_rna_mean.append(np.mean(ed674_rna2))
	ed674_rna_sd.append(np.std(ed674_rna2))
	ed678_rna_mean.append(np.mean(ed678_rna2))
	ed678_rna_sd.append(np.std(ed678_rna2))
	wt_rna_mean.append(np.mean(wt_rna2))
	wt_rna_sd.append(np.std(wt_rna2))
	'''

	os.chdir('/Users/ianseim/Desktop/RNA_structure_project/modern_things/phase_sep_assays/980')




# save phase diagrams
os.chdir('/Users/ianseim/Desktop/RNA_structure_project/modern_things/phase_sep_assays/980/phase_diagrams')

# plot one big phase diagram of all data
matplotlib.rcParams.update({'font.size': 12})

fig, ax = plt.subplots()

x = [np.array(ed80_pro_mean)/100, np.array(ed82_pro_mean)/100, np.array(ed118_pro_mean)/100, np.array(wt_pro_mean)/100, np.array(ed644_pro_mean)/100, np.array(ed674_pro_mean)/100, np.array(ed678_pro_mean)/100]
x_err = [np.array(ed80_pro_sd)/100, np.array(ed82_pro_sd)/100, np.array(ed118_pro_sd)/100, np.array(wt_pro_sd)/100, np.array(ed644_pro_sd)/100, np.array(ed674_pro_sd)/100, np.array(ed678_pro_sd)/100]
y = [np.array(ed80_rna_mean)/100, np.array(ed82_rna_mean)/100, np.array(ed118_rna_mean)/100, np.array(wt_rna_mean)/100, np.array(ed644_rna_mean)/100, np.array(ed674_rna_mean)/100, np.array(ed678_rna_mean)/100]
y_err = [np.array(ed80_rna_sd)/100, np.array(ed82_rna_sd)/100, np.array(ed118_rna_sd)/100, np.array(wt_rna_sd)/100, np.array(ed644_rna_sd)/100, np.array(ed674_rna_sd)/100, np.array(ed678_rna_sd)/100]

for i, xval in enumerate(x):
	for j, xcur in enumerate(xval):
		x_err_cur = x_err[i][j]
		ycur = y[i][j]
		y_err_cur = y_err[i][j]

		plt.errorbar(xcur, ycur, xerr=x_err_cur, yerr=y_err_cur, fmt='none', ecolor='k', capsize=3, linewidth=1)
		# for 1uM + 50nM
		if j == 0:
			plt.plot(xcur, ycur, marker='o', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)
		# for 2uM + 50nM
		elif j == 1:
			plt.plot(xcur, ycur, marker='v', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)
		# for 1uM + 10nM
		elif j == 2:
			plt.plot(xcur, ycur, marker='s', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)
		# for 5uM + 10nM
		elif j == 3:
			plt.plot(xcur, ycur, marker='D', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)

plt.xlabel('Whi3 fluo. int. (a.u.)', fontsize=20)
plt.ylabel('CLN3 fluo. int. (a.u.)', fontsize=20)
ed80 = Line2D([], [], marker='o', markerfacecolor=my_colors[0], markeredgecolor='k', linestyle='none')
ed82 = Line2D([], [], marker='o', markerfacecolor=my_colors[1], markeredgecolor='k', linestyle='none')
ed118 = Line2D([], [], marker='o', markerfacecolor=my_colors[2], markeredgecolor='k', linestyle='none')
ed644 = Line2D([], [], marker='o', markerfacecolor=my_colors[4], markeredgecolor='k', linestyle='none')
ed674 = Line2D([], [], marker='o', markerfacecolor=my_colors[5], markeredgecolor='k', linestyle='none')
ed678 = Line2D([], [], marker='o', markerfacecolor=my_colors[6], markeredgecolor='k', linestyle='none')
wt = Line2D([], [], marker='o', markerfacecolor=my_colors[3], markeredgecolor='k', linestyle='none')
init1 = Line2D([], [], marker='o', markerfacecolor='w', markeredgecolor='k', linestyle='none')
init2 = Line2D([], [], marker='v', markerfacecolor='w', markeredgecolor='k', linestyle='none')
init3 = Line2D([], [], marker='s', markerfacecolor='w', markeredgecolor='k', linestyle='none')
init4 = Line2D([], [], marker='D', markerfacecolor='w', markeredgecolor='k', linestyle='none')
plt.legend([ed80, ed82, ed118, wt, ed644, ed674, ed678, init1, init2, init3, init4], ['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3', r'1' + '$\mu$' + 'M Whi3 + 50nM CLN3', r'2' + '$\mu$' + 'M Whi3 + 50nM CLN3', r'1' + '$\mu$' + 'M Whi3 + 10nM CLN3', r'5' + '$\mu$' +'M Whi3 + 10nM CLN3'], bbox_to_anchor=(1.04, 1), loc='upper left')
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()
#plt.savefig('phase diagram 2+50 init.pdf', bbox_inches='tight')

'''
# plot phase diagram for each mutant
for i, xval in enumerate(x):
	fig, ax = plt.subplots()
	for j, xcur in enumerate(xval):
		x_err_cur = x_err[i][j]
		ycur = y[i][j]
		y_err_cur = y_err[i][j]

		plt.errorbar(xcur, ycur, xerr=x_err_cur, yerr=y_err_cur, fmt='none', ecolor='k', capsize=3, linewidth=1)
		plt.plot(xcur, ycur, marker='o', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)

	plt.xlabel('Whi3 fluo. int.', fontsize=20)
	plt.ylabel('CLN3 fluo. int.', fontsize=20)
	plt.xlim([10000, 70000])
	plt.ylim([25000, 70000])
	ax.set_box_aspect(1)
	plt.tight_layout()
	plt.show()
'''

'''
# plot one big phase diagram for just ed80, ed644, and wt
fig, ax = plt.subplots()

my_colors = ['darkgreen', 'orchid', 'black']

x = [ed80_pro_mean, ed644_pro_mean, wt_pro_mean]
x_err = [ed80_pro_sd, ed644_pro_sd, wt_pro_sd]
y = [ed80_rna_mean, ed644_rna_mean, wt_rna_mean]
y_err = [ed80_rna_sd, ed644_rna_sd, wt_rna_sd]

for i, xval in enumerate(x):
	for j, xcur in enumerate(xval):
		x_err_cur = x_err[i][j]
		ycur = y[i][j]
		y_err_cur = y_err[i][j]

		plt.errorbar(xcur, ycur, xerr=x_err_cur, yerr=y_err_cur, fmt='none', ecolor='k', capsize=3, linewidth=1)
		plt.plot(xcur, ycur, marker='o', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)

plt.xlabel('Whi3 fluo. int.', fontsize=20)
plt.ylabel('CLN3 fluo. int.', fontsize=20)
ed80 = Line2D([], [], marker='o', markerfacecolor=my_colors[0], markeredgecolor='k', linestyle='none')
ed644 = Line2D([], [], marker='o', markerfacecolor=my_colors[1], markeredgecolor='k', linestyle='none')
wt = Line2D([], [], marker='o', markerfacecolor=my_colors[2], markeredgecolor='k', linestyle='none')
plt.legend([ed80, ed644, wt], ['ed80', 'ed644', 'wt'])
ax.set_box_aspect(1)
plt.tight_layout()
#plt.show()
#plt.savefig('phase diagram ed80, ed644, wt, 3 init.pdf', bbox_inches='tight')
'''










