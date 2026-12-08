# analyze .csv files output by trackmate. C2 is RNA channel and where spot detection happens, C1 is protein channel, and masks from C2 are overlaid on C1 and analyed by trackmate

import numpy as np
import csv
import matplotlib.pyplot as plt
import os
import scipy.stats as stats
import scipy.special as sps
from scipy.stats import bootstrap
from scipy.stats import norm
from scipy.stats import mannwhitneyu
from scipy.spatial import distance

os.chdir('whi3_cln3_TIRF_3-31-23/spot statistics')

filenames = os.listdir('.')

#filenames = [file for file in filenames if 'C2' in file]

ed80_RNA_int = []
ed80_pro_int = []
ed82_RNA_int = []
ed82_pro_int = []
ed118_RNA_int = []
ed118_pro_int = []
ed644_RNA_int = []
ed644_pro_int = []
ed674_RNA_int = []
ed674_pro_int = []
ed678_RNA_int = []
ed678_pro_int = []
wt_RNA_int = []
wt_pro_int = []


for file in filenames:

	# group RNAs together
	RNA_ID = file.split('_')[1]

	# load in RNA data
	RNA_x = []
	RNA_y = []
	RNA_int = []
	ind = 0
	with open(file) as f:
		cur = csv.reader(f)
		for row in cur:
			ind += 1
			if ind == 1:
				background = float(row[0])
			if ind > 2:
				RNA_x.append(float(row[4]))
				RNA_y.append(float(row[5]))
				RNA_int.append(float(row[12]) - background)

	# load in corresponding protein data
	'''
	pro_file = 'C1' + file.split('C2')[1]
	pro_x = []
	pro_y = []
	pro_int = []
	ind = 0
	with open(pro_file) as f:
		cur = csv.reader(f)
		for row in cur:
			ind += 1
			if ind == 1:
				background = float(row[0])
			if ind > 2:
				pro_x.append(float(row[4]))
				pro_y.append(float(row[5]))
				pro_int_sub = float(row[12]) - background
				if pro_int_sub < 0:
					pro_int_sub = 0
				pro_int.append(pro_int_sub)
	'''

	# attach data to correct RNA type
	if RNA_ID == 'ed80':
		ed80_RNA_int.append(RNA_int)
		#ed80_pro_int.append(pro_int)
	elif RNA_ID == 'ed82':
		ed82_RNA_int.append(RNA_int)
		#ed82_pro_int.append(pro_int)
	elif RNA_ID == 'ed118':
		ed118_RNA_int.append(RNA_int)
		#ed118_pro_int.append(pro_int)
	elif RNA_ID == 'ed644':
		ed644_RNA_int.append(RNA_int)
		#ed644_pro_int.append(pro_int)
	elif RNA_ID == 'ed674':
		ed674_RNA_int.append(RNA_int)
		#ed674_pro_int.append(pro_int)
	elif RNA_ID == 'ed678':
		ed678_RNA_int.append(RNA_int)
		#ed678_pro_int.append(pro_int)
	elif RNA_ID == 'wt':
		wt_RNA_int.append(RNA_int)
		#wt_pro_int.append(pro_int)

# turn lists of lists back into lists, and filter out data <= 0
ed80_RNA_int2 = []
for block in ed80_RNA_int:
	for el in block:
		if el >= 0:
			ed80_RNA_int2.append(el)
ed80_RNA_int = np.array(ed80_RNA_int2)

'''
ed80_pro_int2 = []
for block in ed80_pro_int:
	for el in block:
		ed80_pro_int2.append(el)
ed80_pro_int = np.array(ed80_pro_int2)
'''

ed82_RNA_int2 = []
for block in ed82_RNA_int:
	for el in block:
		if el >= 0:
			ed82_RNA_int2.append(el)
ed82_RNA_int = np.array(ed82_RNA_int2)
'''

ed82_pro_int2 = []
for block in ed82_pro_int:
	for el in block:
		ed82_pro_int2.append(el)
ed82_pro_int = np.array(ed82_pro_int2)
'''

ed118_RNA_int2 = []
for block in ed118_RNA_int:
	for el in block:
		if el >= 0:
			ed118_RNA_int2.append(el)
ed118_RNA_int = np.array(ed118_RNA_int2)

'''
ed118_pro_int2 = []
for block in ed118_pro_int:
	for el in block:
		ed118_pro_int2.append(el)
ed118_pro_int = np.array(ed118_pro_int2)
'''

ed644_RNA_int2 = []
for block in ed644_RNA_int:
	for el in block:
		if el >= 0:
			ed644_RNA_int2.append(el)
ed644_RNA_int = np.array(ed644_RNA_int2)

'''
ed644_pro_int2 = []
for block in ed644_pro_int:
	for el in block:
		ed644_pro_int2.append(el)
ed644_pro_int = np.array(ed644_pro_int2)
'''

ed674_RNA_int2 = []
for block in ed674_RNA_int:
	for el in block:
		if el >= 0:
			ed674_RNA_int2.append(el)
ed674_RNA_int = np.array(ed674_RNA_int2)

'''
ed674_pro_int2 = []
for block in ed674_pro_int:
	for el in block:
		ed674_pro_int2.append(el)
ed674_pro_int = np.array(ed674_pro_int2)
'''

ed678_RNA_int2 = []
for block in ed678_RNA_int:
	for el in block:
		if el >= 0:
			ed678_RNA_int2.append(el)
ed678_RNA_int = np.array(ed678_RNA_int2)

'''
ed678_pro_int2 = []
for block in ed678_pro_int:
	for el in block:
		ed678_pro_int2.append(el)
ed678_pro_int = np.array(ed678_pro_int2)
'''

wt_RNA_int2 = []
for block in wt_RNA_int:
	for el in block:
		if el >= 0:
			wt_RNA_int2.append(el)
wt_RNA_int = np.array(wt_RNA_int2)

'''
wt_pro_int2 = []
for block in wt_pro_int:
	for el in block:
		wt_pro_int2.append(el)
wt_pro_int = np.array(wt_pro_int2)
'''

os.chdir('..')



# violin plot of RNA intensity

# Mann-Whitney U test
u_ed80_ed82 = mannwhitneyu(ed80_RNA_int, ed82_RNA_int)
print('80-82: ' + str(u_ed80_ed82[1]))
u_ed80_ed118 = mannwhitneyu(ed80_RNA_int, ed118_RNA_int)
print('80-118: ' + str(u_ed80_ed118[1]))
u_ed82_ed118 = mannwhitneyu(ed82_RNA_int, ed118_RNA_int)
print('82-118: ' + str(u_ed82_ed118[1]))
u_ed118_wt = mannwhitneyu(ed118_RNA_int, wt_RNA_int)
print('118-wt: ' + str(u_ed118_wt[1]))
u_ed118_ed644 = mannwhitneyu(ed118_RNA_int, ed644_RNA_int)
print('118-644: ' + str(u_ed118_ed644[1]))


my_colors = ['#31a354', '#a1d99b', '#e5f5e0', 'black', '#cbc9e2', '#756bb1', '#54278f']
fig, ax = plt.subplots()
myplot = plt.violinplot([ed80_RNA_int, ed82_RNA_int, ed118_RNA_int, wt_RNA_int, ed644_RNA_int, ed674_RNA_int, ed678_RNA_int], points=1000, showmedians=True, showextrema=False)
vp = myplot['cmedians']
vp.set_edgecolor('w')
vp.set_linewidth(2)
for i, vp in enumerate(myplot['bodies']):
	vp.set_facecolor(my_colors[i])
	vp.set_edgecolor('k')
	vp.set_linewidth(2)
	vp.set_alpha(1)
plt.ylabel('RNA fluo int', fontsize=20, fontname='Helvetica')
plt.xticks([1,2,3,4,5,6,7],['L1', 'L2', 'L3', 'WT', 'H1', 'H2', 'H3'], fontname='Helvetica')
ax.tick_params(axis='both', which='major', labelsize=15)
#ax.set_box_aspect(1)
plt.ylim([0, 300])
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




'''
### ed 80 ###

# plot histogram of RNA intensities
plt.hist(ed80_RNA_int, density=True, bins=50)
plt.xlabel('RNA puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()

# plot histogram of protein intensities
plt.hist(ed80_pro_int, density=True, bins=50)
plt.xlabel('Whi3 puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()

# calculate per-puncta pro/RNA intensity ratio and plot as a histogram
pro_rna_ratio = np.divide(ed80_pro_int, ed80_RNA_int)
plt.hist(pro_rna_ratio, density=True, bins=50)
plt.xlabel('per-puncta Whi3/RNA intensity ratio', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()



### ed 82 ###

# plot histogram of RNA intensities
plt.hist(ed82_RNA_int, density=True, bins=50)
plt.xlabel('RNA puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()

# plot histogram of protein intensities
plt.hist(ed82_pro_int, density=True, bins=50)
plt.xlabel('Whi3 puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()

# calculate per-puncta pro/RNA intensity ratio and plot as a histogram
pro_rna_ratio = np.divide(ed82_pro_int, ed82_RNA_int)
plt.hist(pro_rna_ratio, density=True, bins=50)
plt.xlabel('per-puncta Whi3/RNA intensity ratio', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.show()
'''


### overlay ###
# plot histogram of RNA intensities
'''

wt_RNA_int = wt_RNA_int[wt_RNA_int < 500]
#count, bins, ignored = plt.hist(wt_RNA_int, density=True, color='k', bins=50, alpha=0.5)
count, bins = np.histogram(wt_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
paramswt = stats.gamma.fit(wt_RNA_int)
shape = paramswt[0]
loc = paramswt[1]
scale = paramswt[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, 'k-', linewidth=2)


ed80_RNA_int = ed80_RNA_int[ed80_RNA_int < 350]
#count, bins, ignored = plt.hist(ed80_RNA_int, density=True, color='b', bins=50, alpha=0.5)
count, bins = np.histogram(ed80_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params80 = stats.gamma.fit(ed80_RNA_int)
shape = params80[0]
loc = params80[1]
scale = params80[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, 'b-', linewidth=2)


ed82_RNA_int = ed82_RNA_int[ed82_RNA_int < 400]
#count, bins, ignored = plt.hist(ed82_RNA_int, density=True, color='cornflowerblue', bins=50, alpha=0.5)
count, bins = np.histogram(ed82_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params82 = stats.gamma.fit(ed82_RNA_int)
shape = params82[0]
loc = params82[1]
scale = params82[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, color='cornflowerblue', linestyle='-', linewidth=2)


ed118_RNA_int = ed118_RNA_int[ed118_RNA_int < 400]
#count, bins, ignored = plt.hist(ed118_RNA_int, density=True, color='navy', bins=50, alpha=0.5)
count, bins = np.histogram(ed118_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params118 = stats.gamma.fit(ed118_RNA_int)
shape = params118[0]
loc = params118[1]
scale = params118[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, color='navy', linestyle='-', linewidth=2)


ed644_RNA_int = ed644_RNA_int[ed644_RNA_int < 1000]
#count, bins, ignored = plt.hist(ed644_RNA_int, density=True, color='r', bins=50, alpha=0.5)
count, bins = np.histogram(ed644_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params644 = stats.gamma.fit(ed644_RNA_int)
shape = params644[0]
loc = params644[1]
scale = params644[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, 'r-', linewidth=2)


ed674_RNA_int = ed674_RNA_int[ed674_RNA_int < 800]
#count, bins, ignored = plt.hist(ed674_RNA_int, density=True, color='tomato', bins=50, alpha=0.5)
count, bins = np.histogram(ed674_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params674 = stats.gamma.fit(ed674_RNA_int)
shape = params674[0]
loc = params674[1]
scale = params674[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, color='tomato', linestyle='-', linewidth=2)


ed678_RNA_int = ed678_RNA_int[ed678_RNA_int < 1000]
#count, bins, ignored = plt.hist(ed678_RNA_int, density=True, color='crimson', bins=50, alpha=0.5)
count, bins = np.histogram(ed678_RNA_int, density=True, bins=50)
# fit a gamma distribution
bins = np.insert(bins, 0, 0)
params678 = stats.gamma.fit(ed678_RNA_int)
shape = params678[0]
loc = params678[1]
scale = params678[2]
y = bins**(shape-1) * (np.exp(-bins/scale) / (sps.gamma(shape)*scale**shape))
plt.plot(bins, y, color='crimson', linestyle='-', linewidth=2)



plt.legend(['wt', 'ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678'])
#plt.legend(['ed80', 'ed82', 'ed118'])
plt.xlabel('RNA puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.xlim([0, 800])
plt.title('1 nM CLN3 + 50 nM Whi3', fontsize=25)
plt.show()
#plt.savefig('all RNA int gamma fits 50 nM Whi3.pdf', bbox_inches='tight')
#plt.close()


# plot means with 99% confidence interval from bootstrapping
rng = np.random.default_rng()

meanwt = np.mean(wt_RNA_int)
gmeanwt = stats.gamma.mean(*paramswt)
res = bootstrap((wt_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=meanwt, scale=res.standard_error)
print(CI)
CIwt = (CI[1] - CI[0])/2

mean80 = np.mean(ed80_RNA_int)
gmean80 = stats.gamma.mean(*params80)
res = bootstrap((ed80_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean80, scale=res.standard_error)
print(CI)
CI80 = (CI[1] - CI[0])/2

mean82 = np.mean(ed82_RNA_int)
gmean82 = stats.gamma.mean(*params82)
res = bootstrap((ed82_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean82, scale=res.standard_error)
print(CI)
CI82 = (CI[1] - CI[0])/2

mean118 = np.mean(ed118_RNA_int)
gmean118 = stats.gamma.mean(*params118)
res = bootstrap((ed118_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean118, scale=res.standard_error)
print(CI)
CI118 = (CI[1] - CI[0])/2

mean644 = np.mean(ed644_RNA_int)
gmean644 = stats.gamma.mean(*params644)
res = bootstrap((ed644_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean644, scale=res.standard_error)
print(CI)
CI644 = (CI[1] - CI[0])/2

mean674 = np.mean(ed674_RNA_int)
gmean674 = stats.gamma.mean(*params674)
res = bootstrap((ed674_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean674, scale=res.standard_error)
print(CI)
CI674 = (CI[1] - CI[0])/2

mean678 = np.mean(ed678_RNA_int)
gmean678 = stats.gamma.mean(*params678)
res = bootstrap((ed678_RNA_int,), np.mean, confidence_level=0.99, random_state=rng)
CI = norm.interval(0.99, loc=mean678, scale=res.standard_error)
print(CI)
CI678 = (CI[1] - CI[0])/2

x = np.arange(7)
y = [mean80, mean82, mean118, meanwt, mean644, mean674, mean678]
gy = [gmean80, gmean82, gmean118, gmeanwt, gmean644, gmean674, gmean678]
CI = [CI80, CI82, CI118, CIwt, CI644, CI674, CI678]

plt.scatter(x, y, color='k', s=20)
plt.scatter(x, gy, color='r', s=10)
plt.errorbar(x, y, CI, ecolor='k', fmt='none')
plt.xticks(np.arange(7), ['ed80', 'ed82', 'ed118', 'wt', 'ed644', 'ed674', 'ed678'])
plt.legend(['sample means', 'gamma fit means', '99% confidence interval'])
plt.xlabel('CLN3 mutant', fontsize=20)
plt.ylabel('RNA mean fluo. intensity', fontsize=20)
plt.title('1 nM CLN3 + 50 nM Whi3', fontsize=25)
#plt.show()
plt.savefig('all RNA mean int with 99% CI.pdf', bbox_inches='tight')
plt.close()


'''



'''
# plot histogram of protein intensities
cutoff = 400

ed80_pro_int = np.array(ed80_pro_int)
ed80_pro_int2 = ed80_pro_int[ed80_pro_int < cutoff]

ed82_pro_int = np.array(ed82_pro_int)
ed82_pro_int2 = ed82_pro_int[ed82_pro_int < cutoff]

ed118_pro_int = np.array(ed118_pro_int)
ed118_pro_int2 = ed118_pro_int[ed118_pro_int < cutoff]

ed644_pro_int = np.array(ed644_pro_int)
ed644_pro_int2 = ed644_pro_int[ed644_pro_int < cutoff]

ed674_pro_int = np.array(ed674_pro_int)
ed674_pro_int2 = ed674_pro_int[ed674_pro_int < cutoff]

ed678_pro_int = np.array(ed678_pro_int)
ed678_pro_int2 = ed678_pro_int[ed678_pro_int < cutoff]

wt_pro_int = np.array(wt_pro_int)
wt_pro_int2 = wt_pro_int[wt_pro_int < cutoff]

#plt.hist(ed80_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed80_pro_int2)
x = np.linspace(min(ed80_pro_int2), max(ed80_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(ed82_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed82_pro_int2)
x = np.linspace(min(ed82_pro_int2), max(ed82_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(ed118_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed118_pro_int2)
x = np.linspace(min(ed118_pro_int2), max(ed118_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(ed644_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed644_pro_int2)
x = np.linspace(min(ed644_pro_int2), max(ed644_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(ed674_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed674_pro_int2)
x = np.linspace(min(ed674_pro_int2), max(ed674_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(ed678_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(ed678_pro_int2)
x = np.linspace(min(ed678_pro_int2), max(ed678_pro_int2), 1000)
plt.plot(x, kde(x))

#plt.hist(wt_pro_int2, density=True, bins=50, alpha=0.5)
kde = stats.gaussian_kde(wt_pro_int2)
x = np.linspace(min(wt_pro_int2), max(wt_pro_int2), 1000)
plt.plot(x, kde(x))

plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('Whi3 puncta mean intensity (a.u.)', fontsize=20)
plt.ylabel('density', fontsize=20)
#plt.show()
plt.savefig('Whi3 puncta.pdf', bbox_inches='tight')
plt.close()


# calculate per-puncta pro/RNA intensity ratio and plot as a histogram
cutoff = 6

# filter out puncta in which the protein intensity is too low, idea is to only look at RNA puncta that actually overlap with protein
pro_cutoff = 50

ed80_pro_int2 = ed80_pro_int[ed80_pro_int > pro_cutoff]
ed80_RNA_int2 = ed80_RNA_int[ed80_pro_int > pro_cutoff]
pro_rna_ratio_ed80 = np.divide(ed80_pro_int2, ed80_RNA_int2)
pro_rna_ratio_ed80 = np.array(pro_rna_ratio_ed80)
pro_rna_ratio_ed80 = pro_rna_ratio_ed80[pro_rna_ratio_ed80 < cutoff]

ed82_pro_int2 = ed82_pro_int[ed82_pro_int > pro_cutoff]
ed82_RNA_int2 = ed82_RNA_int[ed82_pro_int > pro_cutoff]
pro_rna_ratio_ed82 = np.divide(ed82_pro_int2, ed82_RNA_int2)
pro_rna_ratio_ed82 = np.array(pro_rna_ratio_ed82)
pro_rna_ratio_ed82 = pro_rna_ratio_ed82[pro_rna_ratio_ed82 < cutoff]

ed118_pro_int2 = ed118_pro_int[ed118_pro_int > pro_cutoff]
ed118_RNA_int2 = ed118_RNA_int[ed118_pro_int > pro_cutoff]
pro_rna_ratio_ed118 = np.divide(ed118_pro_int2, ed118_RNA_int2)
pro_rna_ratio_ed118 = np.array(pro_rna_ratio_ed118)
pro_rna_ratio_ed118 = pro_rna_ratio_ed118[pro_rna_ratio_ed118 < cutoff]

ed644_pro_int2 = ed644_pro_int[ed644_pro_int > pro_cutoff]
ed644_RNA_int2 = ed644_RNA_int[ed644_pro_int > pro_cutoff]
pro_rna_ratio_ed644 = np.divide(ed644_pro_int2, ed644_RNA_int2)
pro_rna_ratio_ed644 = np.array(pro_rna_ratio_ed644)
pro_rna_ratio_ed644 = pro_rna_ratio_ed644[pro_rna_ratio_ed644 < cutoff]

ed674_pro_int2 = ed674_pro_int[ed674_pro_int > pro_cutoff]
ed674_RNA_int2 = ed674_RNA_int[ed674_pro_int > pro_cutoff]
pro_rna_ratio_ed674 = np.divide(ed674_pro_int2, ed674_RNA_int2)
pro_rna_ratio_ed674 = np.array(pro_rna_ratio_ed674)
pro_rna_ratio_ed674 = pro_rna_ratio_ed674[pro_rna_ratio_ed674 < cutoff]

ed678_pro_int2 = ed678_pro_int[ed678_pro_int > pro_cutoff]
ed678_RNA_int2 = ed678_RNA_int[ed678_pro_int > pro_cutoff]
pro_rna_ratio_ed678 = np.divide(ed678_pro_int2, ed678_RNA_int2)
pro_rna_ratio_ed678 = np.array(pro_rna_ratio_ed678)
pro_rna_ratio_ed678 = pro_rna_ratio_ed678[pro_rna_ratio_ed678 < cutoff]

wt_pro_int2 = wt_pro_int[wt_pro_int > pro_cutoff]
wt_RNA_int2 = wt_RNA_int[wt_pro_int > pro_cutoff]
pro_rna_ratio_wt = np.divide(wt_pro_int2, wt_RNA_int2)
pro_rna_ratio_wt = np.array(pro_rna_ratio_wt)
pro_rna_ratio_wt = pro_rna_ratio_wt[pro_rna_ratio_wt < cutoff]

#plt.hist(pro_rna_ratio_ed80, density=True, bins=100, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed80)
x = np.linspace(min(pro_rna_ratio_ed80), max(pro_rna_ratio_ed80), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed82, density=True, bins=100, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed82)
x = np.linspace(min(pro_rna_ratio_ed82), max(pro_rna_ratio_ed82), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed118, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed118)
x = np.linspace(min(pro_rna_ratio_ed118), max(pro_rna_ratio_ed118), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed644, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed644)
x = np.linspace(min(pro_rna_ratio_ed644), max(pro_rna_ratio_ed644), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed674, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed674)
x = np.linspace(min(pro_rna_ratio_ed674), max(pro_rna_ratio_ed674), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed678, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed678)
x = np.linspace(min(pro_rna_ratio_ed678), max(pro_rna_ratio_ed678), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed678, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_wt)
x = np.linspace(min(pro_rna_ratio_wt), max(pro_rna_ratio_wt), 1000)
plt.plot(x, kde(x))

plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('per-puncta Whi3/RNA intensity ratio', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.title(str(pro_cutoff) + ' < pro', fontsize=20)
#plt.show()
plt.savefig('Whi3-RNA ratio per puncta, ' + str(pro_cutoff) + ' pro cutoff.pdf', bbox_inches='tight')
plt.close()

# calculate per-puncta pro/RNA intensity ratio and plot as a histogram
cutoff = 20

# filter out puncta in which the protein intensity is too low, idea is to only look at RNA puncta that actually overlap with protein
pro_cutoff = 200

ed80_pro_int2 = ed80_pro_int[ed80_pro_int > pro_cutoff]
ed80_RNA_int2 = ed80_RNA_int[ed80_pro_int > pro_cutoff]
pro_rna_ratio_ed80 = np.divide(ed80_pro_int2, ed80_RNA_int2)
pro_rna_ratio_ed80 = np.array(pro_rna_ratio_ed80)
pro_rna_ratio_ed80 = pro_rna_ratio_ed80[pro_rna_ratio_ed80 < cutoff]

ed82_pro_int2 = ed82_pro_int[ed82_pro_int > pro_cutoff]
ed82_RNA_int2 = ed82_RNA_int[ed82_pro_int > pro_cutoff]
pro_rna_ratio_ed82 = np.divide(ed82_pro_int2, ed82_RNA_int2)
pro_rna_ratio_ed82 = np.array(pro_rna_ratio_ed82)
pro_rna_ratio_ed82 = pro_rna_ratio_ed82[pro_rna_ratio_ed82 < cutoff]

ed118_pro_int2 = ed118_pro_int[ed118_pro_int > pro_cutoff]
ed118_RNA_int2 = ed118_RNA_int[ed118_pro_int > pro_cutoff]
pro_rna_ratio_ed118 = np.divide(ed118_pro_int2, ed118_RNA_int2)
pro_rna_ratio_ed118 = np.array(pro_rna_ratio_ed118)
pro_rna_ratio_ed118 = pro_rna_ratio_ed118[pro_rna_ratio_ed118 < cutoff]

ed644_pro_int2 = ed644_pro_int[ed644_pro_int > pro_cutoff]
ed644_RNA_int2 = ed644_RNA_int[ed644_pro_int > pro_cutoff]
pro_rna_ratio_ed644 = np.divide(ed644_pro_int2, ed644_RNA_int2)
pro_rna_ratio_ed644 = np.array(pro_rna_ratio_ed644)
pro_rna_ratio_ed644 = pro_rna_ratio_ed644[pro_rna_ratio_ed644 < cutoff]

ed674_pro_int2 = ed674_pro_int[ed674_pro_int > pro_cutoff]
ed674_RNA_int2 = ed674_RNA_int[ed674_pro_int > pro_cutoff]
pro_rna_ratio_ed674 = np.divide(ed674_pro_int2, ed674_RNA_int2)
pro_rna_ratio_ed674 = np.array(pro_rna_ratio_ed674)
pro_rna_ratio_ed674 = pro_rna_ratio_ed674[pro_rna_ratio_ed674 < cutoff]

ed678_pro_int2 = ed678_pro_int[ed678_pro_int > pro_cutoff]
ed678_RNA_int2 = ed678_RNA_int[ed678_pro_int > pro_cutoff]
pro_rna_ratio_ed678 = np.divide(ed678_pro_int2, ed678_RNA_int2)
pro_rna_ratio_ed678 = np.array(pro_rna_ratio_ed678)
pro_rna_ratio_ed678 = pro_rna_ratio_ed678[pro_rna_ratio_ed678 < cutoff]

wt_pro_int2 = wt_pro_int[wt_pro_int > pro_cutoff]
wt_RNA_int2 = wt_RNA_int[wt_pro_int > pro_cutoff]
pro_rna_ratio_wt = np.divide(wt_pro_int2, wt_RNA_int2)
pro_rna_ratio_wt = np.array(pro_rna_ratio_wt)
pro_rna_ratio_wt = pro_rna_ratio_wt[pro_rna_ratio_wt < cutoff]

#plt.hist(pro_rna_ratio_ed80, density=True, bins=100, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed80)
x = np.linspace(min(pro_rna_ratio_ed80), max(pro_rna_ratio_ed80), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed82, density=True, bins=100, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed82)
x = np.linspace(min(pro_rna_ratio_ed82), max(pro_rna_ratio_ed82), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed118, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed118)
x = np.linspace(min(pro_rna_ratio_ed118), max(pro_rna_ratio_ed118), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed644, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed644)
x = np.linspace(min(pro_rna_ratio_ed644), max(pro_rna_ratio_ed644), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed674, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed674)
x = np.linspace(min(pro_rna_ratio_ed674), max(pro_rna_ratio_ed674), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed678, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_ed678)
x = np.linspace(min(pro_rna_ratio_ed678), max(pro_rna_ratio_ed678), 1000)
plt.plot(x, kde(x))

#plt.hist(pro_rna_ratio_ed678, density=True, bins=20, alpha=0.5)
kde = stats.gaussian_kde(pro_rna_ratio_wt)
x = np.linspace(min(pro_rna_ratio_wt), max(pro_rna_ratio_wt), 1000)
plt.plot(x, kde(x))

plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('per-puncta Whi3/RNA intensity ratio', fontsize=20)
plt.ylabel('density', fontsize=20)
plt.title(str(pro_cutoff) + ' < pro', fontsize=20)
#plt.show()
plt.savefig('Whi3-RNA ratio per puncta, ' + str(pro_cutoff) + ' pro cutoff.pdf', bbox_inches='tight')
plt.close()


# plot per-puncta protein intensity versus RNA intensity
low_cutoff = 50
high_cutoff = 400

ed80_pro_int2 = ed80_pro_int[ed80_pro_int > low_cutoff]
ed80_pro_int3 = ed80_pro_int2[ed80_pro_int2 < high_cutoff]
ed80_RNA_int2 = ed80_RNA_int[ed80_pro_int > low_cutoff]
ed80_RNA_int3 = ed80_RNA_int2[ed80_pro_int2 < high_cutoff]

ed82_pro_int2 = ed82_pro_int[ed82_pro_int > low_cutoff]
ed82_pro_int3 = ed82_pro_int2[ed82_pro_int2 < high_cutoff]
ed82_RNA_int2 = ed82_RNA_int[ed82_pro_int > low_cutoff]
ed82_RNA_int3 = ed82_RNA_int2[ed82_pro_int2 < high_cutoff]

ed118_pro_int2 = ed118_pro_int[ed118_pro_int > low_cutoff]
ed118_pro_int3 = ed118_pro_int2[ed118_pro_int2 < high_cutoff]
ed118_RNA_int2 = ed118_RNA_int[ed118_pro_int > low_cutoff]
ed118_RNA_int3 = ed118_RNA_int2[ed118_pro_int2 < high_cutoff]

ed644_pro_int2 = ed644_pro_int[ed644_pro_int > low_cutoff]
ed644_pro_int3 = ed644_pro_int2[ed644_pro_int2 < high_cutoff]
ed644_RNA_int2 = ed644_RNA_int[ed644_pro_int > low_cutoff]
ed644_RNA_int3 = ed644_RNA_int2[ed644_pro_int2 < high_cutoff]

ed674_pro_int2 = ed674_pro_int[ed674_pro_int > low_cutoff]
ed674_pro_int3 = ed674_pro_int2[ed674_pro_int2 < high_cutoff]
ed674_RNA_int2 = ed674_RNA_int[ed674_pro_int > low_cutoff]
ed674_RNA_int3 = ed674_RNA_int2[ed674_pro_int2 < high_cutoff]

ed678_pro_int2 = ed678_pro_int[ed678_pro_int > low_cutoff]
ed678_pro_int3 = ed678_pro_int2[ed678_pro_int2 < high_cutoff]
ed678_RNA_int2 = ed678_RNA_int[ed678_pro_int > low_cutoff]
ed678_RNA_int3 = ed678_RNA_int2[ed678_pro_int2 < high_cutoff]

wt_pro_int2 = wt_pro_int[wt_pro_int > low_cutoff]
wt_pro_int3 = wt_pro_int2[wt_pro_int2 < high_cutoff]
wt_RNA_int2 = wt_RNA_int[wt_pro_int > low_cutoff]
wt_RNA_int3 = wt_RNA_int2[wt_pro_int2 < high_cutoff]

plt.scatter(ed80_pro_int3, ed80_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed82_pro_int3, ed82_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed118_pro_int3, ed118_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed644_pro_int3, ed644_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed674_pro_int3, ed674_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed678_pro_int3, ed678_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(wt_pro_int3, wt_RNA_int3, marker='o', s=10, alpha=0.5)
plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('Whi3 intensity (a.u.)', fontsize=20)
plt.ylabel('RNA intensity (a.u.)', fontsize=20)
plt.title(str(low_cutoff) + ' < pro < ' + str(high_cutoff), fontsize=20)
#plt.show()
plt.savefig('Whi3 vs RNA per puncta, ' + str(low_cutoff) + ' < pro < ' + str(high_cutoff) + '.pdf', bbox_inches='tight')
plt.close()

# plot per-puncta protein intensity versus RNA intensity
low_cutoff = 400
high_cutoff = 4000

ed80_pro_int2 = ed80_pro_int[ed80_pro_int > low_cutoff]
ed80_pro_int3 = ed80_pro_int2[ed80_pro_int2 < high_cutoff]
ed80_RNA_int2 = ed80_RNA_int[ed80_pro_int > low_cutoff]
ed80_RNA_int3 = ed80_RNA_int2[ed80_pro_int2 < high_cutoff]

ed82_pro_int2 = ed82_pro_int[ed82_pro_int > low_cutoff]
ed82_pro_int3 = ed82_pro_int2[ed82_pro_int2 < high_cutoff]
ed82_RNA_int2 = ed82_RNA_int[ed82_pro_int > low_cutoff]
ed82_RNA_int3 = ed82_RNA_int2[ed82_pro_int2 < high_cutoff]

ed118_pro_int2 = ed118_pro_int[ed118_pro_int > low_cutoff]
ed118_pro_int3 = ed118_pro_int2[ed118_pro_int2 < high_cutoff]
ed118_RNA_int2 = ed118_RNA_int[ed118_pro_int > low_cutoff]
ed118_RNA_int3 = ed118_RNA_int2[ed118_pro_int2 < high_cutoff]

ed644_pro_int2 = ed644_pro_int[ed644_pro_int > low_cutoff]
ed644_pro_int3 = ed644_pro_int2[ed644_pro_int2 < high_cutoff]
ed644_RNA_int2 = ed644_RNA_int[ed644_pro_int > low_cutoff]
ed644_RNA_int3 = ed644_RNA_int2[ed644_pro_int2 < high_cutoff]

ed674_pro_int2 = ed674_pro_int[ed674_pro_int > low_cutoff]
ed674_pro_int3 = ed674_pro_int2[ed674_pro_int2 < high_cutoff]
ed674_RNA_int2 = ed674_RNA_int[ed674_pro_int > low_cutoff]
ed674_RNA_int3 = ed674_RNA_int2[ed674_pro_int2 < high_cutoff]

ed678_pro_int2 = ed678_pro_int[ed678_pro_int > low_cutoff]
ed678_pro_int3 = ed678_pro_int2[ed678_pro_int2 < high_cutoff]
ed678_RNA_int2 = ed678_RNA_int[ed678_pro_int > low_cutoff]
ed678_RNA_int3 = ed678_RNA_int2[ed678_pro_int2 < high_cutoff]

wt_pro_int2 = wt_pro_int[wt_pro_int > low_cutoff]
wt_pro_int3 = wt_pro_int2[wt_pro_int2 < high_cutoff]
wt_RNA_int2 = wt_RNA_int[wt_pro_int > low_cutoff]
wt_RNA_int3 = wt_RNA_int2[wt_pro_int2 < high_cutoff]

plt.scatter(ed80_pro_int3, ed80_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed82_pro_int3, ed82_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed118_pro_int3, ed118_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed644_pro_int3, ed644_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed674_pro_int3, ed674_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(ed678_pro_int3, ed678_RNA_int3, marker='o', s=10, alpha=0.5)
plt.scatter(wt_pro_int3, wt_RNA_int3, marker='o', s=10, alpha=0.5)
plt.legend(['ed80', 'ed82', 'ed118', 'ed644', 'ed674', 'ed678', 'wt'])
plt.xlabel('Whi3 intensity (a.u.)', fontsize=20)
plt.ylabel('RNA intensity (a.u.)', fontsize=20)
plt.title(str(low_cutoff) + ' < pro < ' + str(high_cutoff), fontsize=20)
#plt.show()
plt.savefig('Whi3 vs RNA per puncta, ' + str(low_cutoff) + ' < pro < ' + str(high_cutoff) + '.pdf', bbox_inches='tight')
plt.close()



'''











