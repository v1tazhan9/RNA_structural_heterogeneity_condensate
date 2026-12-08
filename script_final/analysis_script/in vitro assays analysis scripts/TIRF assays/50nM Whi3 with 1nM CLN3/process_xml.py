# process xml files output by trackmate

import os
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import distance

'''

os.chdir('CLN3_TIRF_2-7-23_analysis/wt_xml')

filenames = os.listdir('.')

mean_int = []

fileind = 0
for file in filenames:

	fileind += 1
	print(fileind)

	found_particles = False

	ind = 0
	with open(file) as f:
		for line in f:
			if ind == 0:
				background = float(line)
				ind += 1
			if 'AllSpots' in line:
				found_particles = True
				ind += 1
			if found_particles:
				if ('AllSpots' in line) and (ind > 10):
					found_particles = False
				if 'Spot ID' in line:
					#mean_int.append(float(line[17].split('=')[1].split('"')[1]))
					mean_int.append(float(line.split('<')[1].split(' ')[9].split('=')[1].split('"')[1]) - background)
					ind += 1


os.chdir('..')
plt.hist(mean_int, bins=100)
plt.xlabel('mean intensity', fontsize=20)
plt.ylabel('counts', fontsize=20)
#plt.show()
plt.savefig('wt-cy5-500pM-lp20_exp_1s_all-mean-intensities.pdf', bbox_inches='tight')

'''

# analyze all at once. assuming monomer pop is centered at 45, dimer at 90, trimer at 135,
# tetramer at 180, all +- 22.5

os.chdir('CLN3_TIRF_2-7-23_analysis')

folders = ['ed80_xml', 'ed82_xml', 'ed118_xml', 'ed644_xml', 'ed674_xml', 'ed678_xml', 'wt_xml']
#folders = ['ed80_xml', 'ed82_xml', 'ed118_xml', 'ed644_xml', 'ed678_xml', 'wt_xml']

all_species_hist = []
all_species_count = []

for i, folder in enumerate(folders):

	os.chdir(folder)

	filenames = os.listdir('.')

	mean_int = []
	species_count = []

	fileind = 0
	for file in filenames:

		fileind += 1
		print(fileind)
		print(folder)

		found_particles = False

		ind = 0
		with open(file) as f:
			for line in f:
				if ind == 0:
					background = float(line)
					ind += 1
				if 'AllSpots' in line:
					found_particles = True
				if found_particles:
					ind += 1
					if ('AllSpots' in line) and (ind > 10):
						found_particles = False
					if 'Spot ID' in line:
						#mean_int.append(float(line[17].split('=')[1].split('"')[1]))
						mean_int.append(float(line.split('<')[1].split(' ')[9].split('=')[1].split('"')[1]) - background)
						ind += 1

	# store data for violin plots
	if i == 0:
		ed80_RNA_int = mean_int
	elif i == 1:
		ed82_RNA_int = mean_int
	elif i == 2:
		ed118_RNA_int = mean_int
	elif i == 3:
		ed644_RNA_int = mean_int
	elif i == 4:
		ed674_RNA_int = mean_int
	elif i == 5:
		ed678_RNA_int = mean_int
	elif i == 6:
		wt_RNA_int = mean_int

	# process mean_int array
	mean_int = np.array(mean_int)

	# normalize by monomer intensity of 45 to get each species
	species_hist = mean_int / np.median(mean_int)
	all_species_hist.append(species_hist)

	# count how many of each species there are
	mono_count = np.sum((species_hist >= 0.5) & (species_hist < 1.5))
	dimer_count = np.sum((species_hist >= 1.5) & (species_hist < 2.5))
	trimer_count = np.sum((species_hist >= 2.5) & (species_hist < 3.5))
	tetra_count = np.sum((species_hist >= 3.5) & (species_hist < 4.5))
	penta_count = np.sum((species_hist >= 4.5) & (species_hist < 5.5))

	species_count.append([mono_count, dimer_count, trimer_count, tetra_count, penta_count])
	all_species_count.append(species_count)

	for entry in species_hist:
		print(entry)


	os.chdir('..')



print(all_species_count)

# plot all species histograms on each other
for i in range(len(folders)):
	plt.hist(all_species_hist[i], bins=100, density=True, alpha=0.5)
plt.xlim([0, 5])
plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('multimer size', fontsize=20)
plt.ylabel('prob. density', fontsize=20)
plt.show()
#plt.savefig('uncorrected prob densities of multimers all.pdf', bbox_inches='tight')
#plt.close()

'''
for i in range(len(folders)):
	plt.scatter(np.array([[1, 2, 3, 4, 5]]), all_species_count[i])

plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.show()
'''

# plot corrected species frequencies on each other
ed80_corrected_freqs = [.79, .17, .03, 0, .01]
ed82_corrected_freqs = [.82, .16, .01, 0 ,.01]
ed118_corrected_freqs = [.78, .2, 0, .02, 0]
ed644_corrected_freqs = [.8, .18, 0, .01, .01]
ed674_corrected_freqs = [.84, .15, 0, 0, .01]
ed678_corrected_freqs = [.82, .17, 0, .01, 0]
wt_corrected_freqs = [.84, .13, .02, .01, 0]

plt.plot([1, 2, 3, 4, 5], ed80_corrected_freqs, 'o-', color='b', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], ed82_corrected_freqs, 'o-', color='m', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], ed118_corrected_freqs, 'o-', color='r', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], ed644_corrected_freqs, 'o-', color='g', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], ed674_corrected_freqs, 'o-', color='orange', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], ed678_corrected_freqs, 'o-', color='c', linewidth=2, alpha=0.5)
plt.plot([1, 2, 3, 4, 5], wt_corrected_freqs, 'o-', color='k', linewidth=2, alpha=0.5)

plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('multimer size', fontsize=20)
plt.ylabel('corrected prob. density', fontsize=20)
plt.xticks([1, 2, 3, 4, 5])
plt.show()
#plt.savefig('corrected prob densities of multimers all.pdf', bbox_inches='tight')




# plot violin plots
my_colors = ['#31a354', '#a1d99b', '#e5f5e0', 'black', '#cbc9e2', '#756bb1', '#54278f']
fig, ax = plt.subplots()
myplot = plt.violinplot([ed80_RNA_int, ed82_RNA_int, ed118_RNA_int, wt_RNA_int, ed644_RNA_int, ed674_RNA_int, ed678_RNA_int], points=1000, showmedians=True, showextrema=False)
vp = myplot['cmedians']
vp.set_edgecolor('cyan')
vp.set_linewidth(2)
for i, vp in enumerate(myplot['bodies']):
	vp.set_facecolor(my_colors[i])
	vp.set_edgecolor('k')
	vp.set_linewidth(2)
	vp.set_alpha(1)
plt.ylabel('CLN3 fluo int (a.u.)', fontsize=20, fontname='Helvetica')
plt.xticks([1,2,3,4,5,6,7],['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3'], fontname='Helvetica')
ax.tick_params(axis='both', which='major', labelsize=15)
#ax.set_box_aspect(1)
plt.ylim([0, 100])
plt.tight_layout()
plt.show()



# compute jensen-shannon distances between all pairs of distributions and plot in heatmap
dists = [ed80_RNA_int, ed82_RNA_int, ed118_RNA_int, wt_RNA_int, ed644_RNA_int, ed674_RNA_int, ed678_RNA_int]
maxmax = [np.max(dist) for dist in dists]

JSDs = np.zeros([7, 7])

for i, dist1 in enumerate(dists):
	for j, dist2 in enumerate(dists):
		if j > i:
			# diagonal element is always 0
			JSDs[i,i] = 0
			probs1 = np.histogram(dist1, bins=np.linspace(0, np.max(maxmax), 1000))
			probs2 = np.histogram(dist2, bins=np.linspace(0, np.max(maxmax), 1000))
			jsd = distance.jensenshannon(probs1[0], probs2[0])
			JSDs[i,j] = jsd
			JSDs[j,i] = jsd
	print(i)

fig, ax = plt.subplots()
plt.imshow(JSDs, cmap='hot')
cbar = plt.colorbar()
cbar.set_label('JSD')
ax.set_xticks([0, 1, 2, 3, 4, 5, 6])
ax.set_yticks([0, 1, 2, 3, 4, 5, 6])
ax.set_xticklabels(['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3'])
ax.set_yticklabels(['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3'])
plt.show()

print('average JSD among low ED seqs: ' + str(np.mean([JSDs[0, 1], JSDs[0, 2], JSDs[1, 2]])))
print('average JSD between low ED seqs and WT: ' + str(np.mean([JSDs[0, 3], JSDs[1, 3], JSDs[2, 3]])))
print('average JSD between low ED seqs and high ED seqs: ' + str(np.mean([JSDs[0, 4], JSDs[0, 5], JSDs[0, 6], JSDs[1, 4], JSDs[1, 5], JSDs[1, 6], JSDs[2, 4], JSDs[2, 5], JSDs[2, 6]])))
print('average JSD among high ED seqs: ' + str(np.mean([JSDs[4, 5], JSDs[4, 6], JSDs[5, 6]])))
print('average JSD between high ED seqs and WT: ' + str(np.mean([JSDs[4, 3], JSDs[5, 3], JSDs[6, 3]])))










