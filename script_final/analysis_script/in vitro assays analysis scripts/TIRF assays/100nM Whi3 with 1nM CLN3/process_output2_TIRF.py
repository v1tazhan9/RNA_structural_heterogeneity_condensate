# process .csv files from output2

import os
import numpy as np
import matplotlib.pyplot as plt
import csv
import math
from scipy.optimize import curve_fit, differential_evolution
from scipy import stats
from matplotlib.lines import Line2D


# define single exponential function to fit to size vs conc data

def singleExp(size, A, tau, B):
	return A * (1 - np.exp(-size / tau)) + B

'''
def singleExp(size, A, tau):
	return A*(1 - np.exp(-size / tau))
'''

os.chdir('output1')


# open areas + centroids data
files = os.listdir('.')
files = [file for file in files if '.csv' in file]
files = [file for file in files if 'areas-centroids' in file]

# store replicates for each mutant together as a list of lists to keep centroid info 
# relevant
ed80_radius = []
ed80_intensity = []
ed80_interface = []
ed80_interface_sd = []
ed82_radius = []
ed82_intensity = []
ed82_interface = []
ed82_interface_sd = []
ed118_radius = []
ed118_intensity = []
ed118_interface = []
ed118_interface_sd = []
ed644_radius = []
ed644_intensity = []
ed644_interface = []
ed644_interface_sd = []
ed674_radius = []
ed674_intensity = []
ed674_interface = []
ed674_interface_sd = []
ed678_radius = []
ed678_intensity = []
ed678_interface = []
ed678_interface_sd = []
wt_radius = []
wt_intensity = []
wt_interface = []
wt_interface_sd = []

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

	#filename = file.split('_')[0] + '_' + file.split('_')[1] + '_' + file.split('_')[2] + '_' + file.split('_')[3] + '_' + file.split('_')[4] + '_binary-centroids_protein_intensities.csv'
	filename = file.split('_')[0] + '_' + file.split('_')[1] + '_' + file.split('_')[2] + '_' + file.split('_')[3] + '_' + file.split('_')[4] + '_binary-centroids_RNA_intensities.csv'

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

	# store data in appropriate container
	if 'ed80' in file:
		ed80_radius.append(radius)
		ed80_intensity.append(intensity_ordered)
	elif 'ed82' in file:
		ed82_radius.append(radius)
		ed82_intensity.append(intensity_ordered)
	elif 'ed118' in file:
		ed118_radius.append(radius)
		ed118_intensity.append(intensity_ordered)
	elif 'ed644' in file:
		ed644_radius.append(radius)
		ed644_intensity.append(intensity_ordered)
	elif 'ed674' in file:
		ed674_radius.append(radius)
		ed674_intensity.append(intensity_ordered)
	elif 'ed678' in file:
		ed678_radius.append(radius)
		ed678_intensity.append(intensity_ordered)
	elif 'wt' in file:
		wt_radius.append(radius)
		wt_intensity.append(intensity_ordered)

	os.chdir('../output1')




# loop through all and plot together
os.chdir('../output3')
all_radii = [ed80_radius, ed82_radius, ed118_radius, ed644_radius, ed674_radius, ed678_radius, wt_radius]
all_intensity_ordered = [ed80_intensity, ed82_intensity, ed118_intensity, ed644_intensity, ed674_intensity, ed678_intensity, wt_intensity]

#fig, ax = plt.subplots()
# all colors
#my_colors = ['darkgreen', 'mediumseagreen', 'chartreuse', 'orchid', 'magenta', 'blueviolet', 'black']

my_colors = ['#31a354', '#a1d99b', '#e5f5e0', 'black', '#cbc9e2', '#756bb1', '#54278f']

for i, cur_radius in enumerate(all_radii):

	cur_intensity_ordered = all_intensity_ordered[i]

	radius = []
	intensity_ordered = []
	for item in cur_radius:
		for piece in item:
			radius.append(piece)
	for item in cur_intensity_ordered:
		for piece in item:
			intensity_ordered.append(piece)

	# sort both by ascending order in radius
	intensity_ordered_sorted = [x for _,x in sorted(zip(radius, intensity_ordered))]
	radius_sorted = sorted(radius)

	# record number of puncta and intensities above radius for each condition
	radius = np.array(radius)
	intensity_ordered = np.array(intensity_ordered)
	radius_cutoff = 0
	if i == 0:
		num_ed80 = len(radius)
		intensity_80 = intensity_ordered[radius > radius_cutoff]
	elif i == 1:
		num_ed82 = len(radius)
		intensity_82 = intensity_ordered[radius > radius_cutoff]
	elif i == 2:
		num_ed118 = len(radius)
		intensity_118 = intensity_ordered[radius > radius_cutoff]
	elif i == 3:
		num_ed644 = len(radius)
		intensity_644 = intensity_ordered[radius > radius_cutoff]
	elif i == 4:
		num_ed674 = len(radius)
		intensity_674 = intensity_ordered[radius > radius_cutoff]
	elif i == 5:
		num_ed678 = len(radius)
		intensity_678 = intensity_ordered[radius > radius_cutoff]
	elif i == 6:
		num_wt = len(radius)
		intensity_wt = intensity_ordered[radius > radius_cutoff]

	# plot area vs concentration
	
	fig, ax = plt.subplots()
	plt.scatter(radius, intensity_ordered, edgecolor='k', c=my_colors[i], alpha=0.4)
	plt.xlabel('radius (' + '$\mu$' + 'm)', fontsize=20)
	#plt.ylabel('Whi3 fluo. int. (a.u.)', fontsize=20)
	plt.ylabel('CLN3 fluo. int. (a.u.)', fontsize=20)
	

	# plot linearized transform of area vs conc
	'''
	params_fit, pcov_fit = curve_fit(singleExp, radius[20:-1], intensity_ordered[20:-1])
	A_fit, tau_fit, B_fit = params_fit
	fig, ax = plt.subplots()
	plt.scatter(radius, np.log(A_fit+B_fit-intensity_ordered), edgecolor='k', c=my_colors[i], alpha=0.4)
	plt.xlabel('radius (' + '$\mu$' + 'm)', fontsize=20)
	#plt.ylabel('Whi3 fluo. int. (a.u.)', fontsize=20)
	plt.ylabel('CLN3 fluo. int. (a.u.)', fontsize=20)
	'''

	
	if i == 0:
		title = 'ed80'
		plt.title(title, fontsize=20)
	elif i == 1:
		title = 'ed82'
		plt.title(title, fontsize=20)
	elif i == 2:
		title = 'ed118'
		plt.title(title, fontsize=20)
	elif i == 3:
		title = 'ed644'
		plt.title(title, fontsize=20)
	elif i == 4:
		title = 'ed674'
		plt.title(title, fontsize=20)
	elif i == 5:
		title = 'ed678'
		plt.title(title, fontsize=20)
	elif i == 6:
		title = 'wt'
		plt.title(title, fontsize=20)
	
	
	# calculate moving average with error bars
	'''
	intensity_ordered_sorted = np.array(intensity_ordered_sorted)
	radius_sorted = np.array(radius_sorted)
	window_size=30
	#mov_avg = np.convolve(intensity_ordered_sorted, np.ones(window_size)/window_size, mode='valid')
	mov_avg = []
	mov_std = []
	for j in range(len(intensity_ordered_sorted)-window_size+1):
		cur_data = intensity_ordered_sorted[j:j+window_size]
		mov_avg.append(np.mean(cur_data))
		mov_std.append(np.std(cur_data, ddof=1))

	startind = int(window_size/2)
	endind = int(startind + len(radius_sorted)-window_size+1)
	#plt.errorbar(radius_sorted[startind:endind:window_size], mov_avg[0::window_size], yerr=mov_std[0::window_size], fmt='none', ecolor=my_colors[i], alpha=0.3)
	plt.errorbar(radius_sorted[startind:endind:window_size], mov_avg[0::window_size], yerr=mov_std[0::window_size], fmt='none', ecolor='k')
	#plt.plot(radius_sorted[startind:endind], mov_avg, c=my_colors[i], linewidth=3)
	plt.plot(radius_sorted[startind:endind], mov_avg, c='k', linewidth=3)
	'''

	# fit a single exponential model to the raw data (fit not as good)
	'''
	params_fit, pcov_fit = curve_fit(singleExp, radius[20:-1], intensity_ordered[20:-1])
	A_fit, tau_fit, B_fit = params_fit
	x_plot = np.linspace(min(radius), max(radius), 100)
	y_plot = singleExp(x_plot, A_fit, tau_fit, B_fit)
	plt.plot(x_plot, y_plot, c='r', linewidth=1)
	plt.axvline(x=4*tau_fit, c='r', linewidth=1)

	# 4*tau is radius at which intensity reaches 93.75% of its plateau value
	tau_sd = np.sqrt(np.diag(pcov_fit))[1]
	print(str(4*tau_fit) + '+-' + str(tau_sd))
	'''

	# fit a single exponential model to the moving average
	'''
	params_fit, pcov_fit = curve_fit(singleExp, radius_sorted[startind:endind], mov_avg)
	A_fit, tau_fit, B_fit = params_fit
	x_plot = np.linspace(min(radius), max(radius), 100)
	y_plot = singleExp(x_plot, A_fit, tau_fit, B_fit)
	plt.plot(x_plot, y_plot, c='r', linewidth=1)

	# -ln(0.05*((A+B)/A)) * tau is radius at which intensity reaches 95% of its plateau value, weird bc of weird B_fit
	factor = -np.log(0.05*((A_fit+B_fit)/A_fit))
	tau_sd = np.sqrt(np.diag(pcov_fit)*factor)[1]
	print(str(tau_fit*factor) + '+-' + str(tau_sd))
	plt.plot(tau_fit*factor, singleExp(tau_fit*factor, A_fit, tau_fit, B_fit), marker='X', color='r', markeredgecolor='k', markersize=10)
	interface = Line2D([], [], marker='X', color='r', markeredgecolor='k', markersize=10)
	plt.legend([interface], [r'interface width = ' + np.str(np.round(tau_fit*factor, 1)) + '$\pm$' + np.str(np.round(tau_sd, 3)) + ' ' + '$\mu$' + 'm'])
	'''

	# fit a single exponential model to the normalized moving average
	'''
	mov_avg = np.array(mov_avg)
	mov_avg = mov_avg - np.min(mov_avg)
	mov_avg = mov_avg/np.max(mov_avg)

	plt.plot(radius_sorted[startind:endind] - np.min(radius_sorted[startind:endind]), mov_avg, c='k', linewidth=3)

	params_fit, pcov_fit = curve_fit(singleExp, radius_sorted[startind:endind] - np.min(radius_sorted[startind:endind]), mov_avg)
	A_fit, tau_fit = params_fit
	x_plot = np.linspace(0, max(radius), 100)
	y_plot = singleExp(x_plot, A_fit, tau_fit)
	plt.plot(x_plot, y_plot, c='r', linewidth=1)

	# -ln(0.05) * tau is radius at which intensity reaches 95% of its plateau value after normalization
	tau_sd = np.sqrt(np.diag(pcov_fit) * -np.log(0.05))[1]
	print(str(tau_fit*-np.log(0.05) + np.min(radius_sorted[startind:endind])) + '+-' + str(tau_sd))
	plt.axvline(x=tau_fit*-np.log(0.05), c='r', linewidth=1)
	'''

	#plt.ylim([17000, 46000])
	#plt.xlim([0.33, 0.7])
	
	
	ax.set_box_aspect(1)
	plt.tight_layout()
	plt.show()
	#plt.savefig(title + 'radius vs Whi3 centroid intensity.pdf', bbox_inches='tight')
	#plt.savefig(title + 'radius vs CLN3 centroid intensity.pdf', bbox_inches='tight')
	

	# plot interface params +- 95% error (2 standard deviations on either side)
	'''
	plt.errorbar(i+1, tau_fit*factor, yerr=tau_sd*2, fmt='none', ecolor='k', capsize=3, linewidth=1)
	plt.plot(i+1, tau_fit*factor, marker='o', markeredgecolor='k', markerfacecolor=my_colors[i])
	'''

#plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'], loc='lower right')
#plt.show()
#plt.savefig('all mutants radius vs Whi3 centroid intensity better.pdf', bbox_inches='tight')
#plt.savefig('all mutants radius vs CLN3 centroid intensity better.pdf', bbox_inches='tight')


# plot total number of puncta (total over all frames)
fig, ax = plt.subplots()
x = [1, 2, 3, 4, 5, 6, 7]
y = [num_ed80, num_ed82, num_ed118, num_ed644, num_ed674, num_ed678, num_wt]
plt.scatter(x, y, c='k')
labels = ['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt']
plt.xticks([1, 2, 3, 4, 5, 6, 7], labels)
plt.ylabel('total num detected puncta', fontsize=20)
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()


# plot average density of puncta per square micron (per frame)
ed80_densities = []
for radii in ed80_radius:
	ed80_densities.append(len(radii) / (132**2))
ed80_mean_density = np.mean(ed80_densities)
n = len(ed80_densities)
ed80_CI_density = stats.sem(ed80_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed82_densities = []
for radii in ed82_radius:
	ed82_densities.append(len(radii) / (132**2))
ed82_mean_density = np.mean(ed82_densities)
n = len(ed82_densities)
ed82_CI_density = stats.sem(ed82_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed118_densities = []
for radii in ed118_radius:
	ed118_densities.append(len(radii) / (132**2))
ed118_mean_density = np.mean(ed118_densities)
n = len(ed118_densities)
ed118_CI_density = stats.sem(ed118_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed644_densities = []
for radii in ed644_radius:
	ed644_densities.append(len(radii) / (132**2))
ed644_mean_density = np.mean(ed644_densities)
n = len(ed644_densities)
ed644_CI_density = stats.sem(ed644_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed674_densities = []
for radii in ed674_radius:
	ed674_densities.append(len(radii) / (132**2))
ed674_mean_density = np.mean(ed674_densities)
n = len(ed674_densities)
ed674_CI_density = stats.sem(ed674_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed678_densities = []
for radii in ed678_radius:
	ed678_densities.append(len(radii) / (132**2))
ed678_mean_density = np.mean(ed678_densities)
n = len(ed678_densities)
ed678_CI_density = stats.sem(ed678_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

wt_densities = []
for radii in wt_radius:
	wt_densities.append(len(radii) / (132**2))
wt_mean_density = np.mean(wt_densities)
n = len(wt_densities)
wt_CI_density = stats.sem(wt_densities) * stats.t.ppf((1 + 0.95) / 2., n-1)

fig, ax = plt.subplots()
x = [1, 2, 3, 4, 5, 6, 7]
y = [ed80_mean_density, ed82_mean_density, ed118_mean_density, ed644_mean_density, ed674_mean_density, ed678_mean_density, wt_mean_density]
yerrs = [ed80_CI_density, ed82_CI_density, ed118_CI_density, ed644_CI_density, ed674_CI_density, ed678_CI_density, wt_CI_density]
plt.errorbar(x, y, yerrs, fmt='none', c='k')
plt.scatter(x, y, c=my_colors, edgecolor='k', s=100)
labels = ['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt']
plt.xticks([1, 2, 3, 4, 5, 6, 7], labels)
plt.ylabel(r'density of puncta (' + '$\mu m^{-2}$' + ')', fontsize=20)
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()


# plot average radius of puncta
ed80_radii = []
for radii in ed80_radius:
	for radius in radii:
		ed80_radii.append(radius)
ed80_mean_radius = np.mean(ed80_radii)
n = len(ed80_radii)
ed80_CI_radius = stats.sem(ed80_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed82_radii = []
for radii in ed82_radius:
	for radius in radii:
		ed82_radii.append(radius)
ed82_mean_radius = np.mean(ed82_radii)
n = len(ed82_radii)
ed82_CI_radius = stats.sem(ed82_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed118_radii = []
for radii in ed118_radius:
	for radius in radii:
		ed118_radii.append(radius)
ed118_mean_radius = np.mean(ed118_radii)
n = len(ed118_radii)
ed118_CI_radius = stats.sem(ed118_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed644_radii = []
for radii in ed644_radius:
	for radius in radii:
		ed644_radii.append(radius)
ed644_mean_radius = np.mean(ed644_radii)
n = len(ed644_radii)
ed644_CI_radius = stats.sem(ed644_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed674_radii = []
for radii in ed674_radius:
	for radius in radii:
		ed674_radii.append(radius)
ed674_mean_radius = np.mean(ed674_radii)
n = len(ed674_radii)
ed674_CI_radius = stats.sem(ed674_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

ed678_radii = []
for radii in ed678_radius:
	for radius in radii:
		ed678_radii.append(radius)
ed678_mean_radius = np.mean(ed678_radii)
n = len(ed678_radii)
ed678_CI_radius = stats.sem(ed678_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

wt_radii = []
for radii in wt_radius:
	for radius in radii:
		wt_radii.append(radius)
wt_mean_radius = np.mean(wt_radii)
n = len(wt_radii)
wt_CI_radius = stats.sem(wt_radii) * stats.t.ppf((1 + 0.95) / 2., n-1)

fig, ax = plt.subplots()
x = [1, 2, 3, 4, 5, 6, 7]
y = [ed80_mean_radius, ed82_mean_radius, ed118_mean_radius, wt_mean_radius, ed644_mean_radius, ed674_mean_radius, ed678_mean_radius]
yerrs = [ed80_CI_radius, ed82_CI_radius, ed118_CI_radius, wt_CI_radius, ed644_CI_radius, ed674_CI_radius, ed678_CI_radius]
for i, x_cur in enumerate(x):
	plt.errorbar(x_cur, y[i], yerrs[i], fmt='none', c='k', capsize=3)
	plt.plot(x_cur, y[i], 'o', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)
labels = ['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3']
plt.xticks([1, 2, 3, 4, 5, 6, 7], labels)
plt.ylabel(r'radius (' + '$\mu m$' + ')', fontsize=20)
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()


# plot RNA (protein) intensity of puncta above a fixed radius (0.5 um)
fig, ax = plt.subplots()
myplot = plt.violinplot([intensity_80, intensity_82, intensity_118, intensity_wt, intensity_644, intensity_674, intensity_678], points=100, showmedians=True, showextrema=False)
vp = myplot['cmedians']
vp.set_edgecolor('w')
vp.set_linewidth(2)
for i, vp in enumerate(myplot['bodies']):
	vp.set_facecolor(my_colors[i])
	vp.set_edgecolor('k')
	vp.set_linewidth(2)
	vp.set_alpha(1)
plt.ylabel('RNA fluo int', fontsize=20, fontname='Helvetica')
plt.xticks([1,2,3,4,5,6,7],['LED1', 'LED2', 'LED3', 'WT', 'HED1', 'HED2', 'HED3'], fontname='Helvetica')
ax.tick_params(axis='both', which='major', labelsize=15)
plt.ylim([4000, 40000])
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()

'''
fig, ax = plt.subplots()
x = [1, 2, 3, 4, 5, 6, 7]
y = [np.mean(intensity_80), np.mean(intensity_82), np.mean(intensity_118), np.mean(intensity_644), np.mean(intensity_674), np.mean(intensity_678), np.mean(intensity_wt)]
yerrs = []
intensities = [intensity_80, intensity_82, intensity_118, intensity_644, intensity_674, intensity_678, intensity_wt]
for vals in intensities:
	n = len(vals)
	yerrs.append(stats.sem(vals) * stats.t.ppf((1 + 0.95) / 2., n-1))
plt.errorbar(x, y, yerrs, fmt='none', c='k')
plt.scatter(x, y, c=my_colors, edgecolor='k', s=100)
labels = ['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt']
plt.xticks([1, 2, 3, 4, 5, 6, 7], labels)
plt.ylabel('Whi3 fluo int (a.u.)', fontsize=20)
#plt.ylabel('CLN3 fluo int (a.u.)', fontsize=20)
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()
'''
# for interface plots
'''
labels = ['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt']
plt.xticks([1, 2, 3, 4, 5, 6, 7], labels)
#plt.ylabel(r'Whi3 interface width (' + '$\mu$' + 'm)', fontsize=20)
plt.ylabel(r'CLN3 interface width (' + '$\mu$' + 'm)', fontsize=20)
plt.ylim([1.2, 2])
ax.set_box_aspect(1)
plt.tight_layout()
#plt.show()
#plt.savefig('all mutants Whi3 interface.pdf', bbox_inches='tight')
plt.savefig('all mutants CLN3 interface.pdf', bbox_inches='tight')
'''

os.chdir('../output1')



# plot line profile
x = [0,
0.11,
0.22,
0.33,
0.44,
0.55,
0.66,
0.77,
0.88,
0.99,
1.1,
1.21,
1.32,
1.43,
1.54,
1.65,
1.76,
1.87,
1.98,
2.09,
2.2,
2.31,
2.42,
2.53,
2.64,
2.75,
2.86,
2.97,
3.08,
3.19,
3.3,
3.41,
3.52,
3.63,
3.74,
3.85,
3.96,
4.07,
4.18,
4.29,
4.4,
4.51,
4.62,
4.73,
4.84,
4.95,
5.06,
5.17,
5.28,
5.39,
5.5,
5.61,
5.72,
5.83]
y = [345.931,
354.645,
390.59,
437.953,
490.534,
654.569,
1218.408,
2452.302,
4141.231,
5655.25,
6211.871,
5585.726,
4086.522,
2353.006,
1195.224,
664.319,
505.307,
500.731,
498.684,
527.829,
604.662,
784.73,
1032.624,
1544.637,
2681.816,
4601.599,
7207.813,
10179.416,
12292.482,
12656.184,
11340.78,
8494.252,
5438.248,
2988.604,
1502.19,
924.183,
681.228,
531.38,
448.805,
441.918,
510.692,
811.977,
1510.342,
2525.237,
3510.191,
3943.951,
3502.876,
2571.731,
1512.252,
728.688,
412.652,
323.703,
283.057,
268.75]
fig, ax = plt.subplots()
plt.plot(x, y, 'k', linewidth=2)
plt.xlabel(r'distance (' + '$\mu m$' + ')', fontsize=20)
plt.ylabel('CLN fluo int (a.u.)', fontsize=20)
plt.tight_layout()
plt.show()

