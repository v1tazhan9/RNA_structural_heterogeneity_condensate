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

os.chdir('1uM_50nM/2023-07-27/output1')


# open areas + centroids data


files = os.listdir('.')
files = [file for file in files if '.csv' in file]
files = [file for file in files if 'areas-centroids' in file]

# store replicates for each mutant together as a list of lists to keep centroid info 
# relevant
ed80_radius = []
ed80_intensity = []
#ed80_mean = []
#ed80_CI = []
ed82_radius = []
ed82_intensity = []
#ed82_mean = []
#ed82_CI = []
ed118_radius = []
ed118_intensity = []
#ed118_mean = []
#ed118_CI = []
ed644_radius = []
ed644_intensity = []
#ed644_mean = []
#ed644_CI = []
ed674_radius = []
ed674_intensity = []
#ed674_mean = []
#ed674_CI = []
ed678_radius = []
ed678_intensity = []
#ed678_mean = []
#ed678_CI = []
wt_radius = []
wt_intensity = []
#wt_mean = []
#wt_CI = []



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

	#filename = file.split('_')[0] + '_binary-centroids_protein_intensities.csv'
	filename = file.split('_')[0] + '_binary-centroids_RNA_intensities.csv'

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
my_colors = ['darkgreen', 'mediumseagreen', 'chartreuse', 'orchid', 'magenta', 'blueviolet', 'black']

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

	# plot area vs concentration
	
	fig, ax = plt.subplots()
	plt.scatter(radius, intensity_ordered, edgecolor='k', c=my_colors[i], alpha=0.4)

	# mark n points corresponding to the largest radii
	count = 50
	my_radius = 0
	for radius_cutoff in radius_sorted:
		if sum(radius_sorted > radius_cutoff) <= count:
			my_radius = radius_cutoff
			break
	radius = np.array(radius)
	intensity_ordered = np.array(intensity_ordered)
	plt.plot(radius[radius > my_radius], intensity_ordered[radius > my_radius], 'kx', markersize=10, markeredgewidth=3)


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
		ed80_mean = np.mean(intensity_ordered[radius > my_radius])
		ed80_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 1:
		title = 'ed82'
		plt.title(title, fontsize=20)
		ed82_mean = np.mean(intensity_ordered[radius > my_radius])
		ed82_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 2:
		title = 'ed118'
		plt.title(title, fontsize=20)
		ed118_mean = np.mean(intensity_ordered[radius > my_radius])
		ed118_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 3:
		title = 'ed644'
		plt.title(title, fontsize=20)
		ed644_mean = np.mean(intensity_ordered[radius > my_radius])
		ed644_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 4:
		title = 'ed674'
		plt.title(title, fontsize=20)
		ed674_mean = np.mean(intensity_ordered[radius > my_radius])
		ed674_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 5:
		title = 'ed678'
		plt.title(title, fontsize=20)
		ed678_mean = np.mean(intensity_ordered[radius > my_radius])
		ed678_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	elif i == 6:
		title = 'wt'
		plt.title(title, fontsize=20)
		wt_mean = np.mean(intensity_ordered[radius > my_radius])
		wt_CI = np.std(intensity_ordered[radius > my_radius], ddof=1)# / np.sqrt(len(intensity_ordered[radius > my_radius])) * stats.t(df=len(intensity_ordered[radius > my_radius])-1).ppf(0.975)
	
	
	# calculate moving average with error bars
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
	#plt.errorbar(radius_sorted[startind:endind:window_size], mov_avg[0::window_size], yerr=mov_std[0::window_size], fmt='none', ecolor='k')
	#plt.plot(radius_sorted[startind:endind], mov_avg, c=my_colors[i], linewidth=3)
	#plt.plot(radius_sorted[startind:endind], mov_avg, c='k', linewidth=3)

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
	#plt.plot(x_plot, y_plot, c='r', linewidth=1)

	# -ln(0.05*((A+B)/A)) * tau is radius at which intensity reaches 95% of its plateau value, weird bc of weird B_fit
	factor = -np.log(0.05*((A_fit+B_fit)/A_fit))
	tau_sd = np.sqrt(np.diag(pcov_fit)*factor)[1]
	print(str(tau_fit*factor) + '+-' + str(tau_sd))
	#plt.plot(tau_fit*factor, singleExp(tau_fit*factor, A_fit, tau_fit, B_fit), marker='X', color='r', markeredgecolor='k', markersize=10)
	interface = Line2D([], [], marker='X', color='r', markeredgecolor='k', markersize=10)
	#plt.legend([interface], [r'interface width = ' + np.str(np.round(tau_fit*factor, 1)) + '$\pm$' + np.str(np.round(tau_sd, 3)) + ' ' + '$\mu$' + 'm'])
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
	#plt.show()
	#plt.savefig(title + 'radius vs CLN3 centroid intensity.pdf', bbox_inches='tight')
	#plt.savefig(title + 'radius vs Whi3 centroid intensity.pdf', bbox_inches='tight')

	# plot interface params +- 95% error (2 standard deviations on either side)
	'''
	plt.errorbar(i+1, tau_fit*factor, yerr=tau_sd*2, fmt='none', ecolor='k', capsize=3, linewidth=1)
	plt.plot(i+1, tau_fit*factor, marker='o', markeredgecolor='k', markerfacecolor=my_colors[i])
	'''

#plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'], loc='lower right')
#plt.show()
#plt.savefig('all mutants radius vs Whi3 centroid intensity better.pdf', bbox_inches='tight')
#plt.savefig('all mutants radius vs CLN3 centroid intensity better.pdf', bbox_inches='tight')




# plot mean +- 95% CI for Whi3, CLN3 separately
fig, ax = plt.subplots()
x = [0, 1, 2, 3, 4, 5, 6]
y = [ed80_mean, ed82_mean, ed118_mean, ed644_mean, ed674_mean, ed678_mean, wt_mean]
yerr = [ed80_CI, ed82_CI, ed118_CI, ed644_CI, ed674_CI, ed678_CI, wt_CI]
for i in range(7):
	plt.errorbar(x[i], y[i], yerr=yerr[i], fmt='none', ecolor='k', capsize=3, linewidth=1)
	plt.plot(x[i], y[i], marker='o', markerfacecolor=my_colors[i], markeredgecolor='k', markersize=10)
	
ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
ax.set_xticklabels(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
#plt.ylabel('mean Whi3 fluo. int.', fontsize=20)
plt.ylabel('mean CLN3 fluo. int.', fontsize=20)
ax.set_box_aspect(1)
plt.tight_layout()
plt.show()
#plt.savefig('mean CLN3 fluo int.pdf', bbox_inches='tight')
#plt.savefig('mean Whi3 fluo int.pdf', bbox_inches='tight')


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






