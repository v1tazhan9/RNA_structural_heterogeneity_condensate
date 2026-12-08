# evolve high ED CLN3. This script assumes you want to add a T7 promoter right in front of the
# designed DNA sequence for inserting into a PJET backbone

# constraints:
# 1) preservation of the nt content within some %
# 2) neither destruction nor creation of Whi3 binding sites (UGCAU)
# 3) preservation of the fractional codon usage relative to WT within the CDS within some %


# import all needed modules
import time
t0 = time.time()
import numpy as np
from joblib import Parallel, delayed, cpu_count
import re
import csv
import matplotlib.pyplot as plt
import RNA

# determine number of available CPUs
print('# of available CPUs: ' + str(cpu_count()))



# nt pool
nts = ['a', 'u', 'g', 'c']

# dictionaries of codons
codons_to_aa = {'uuu':'phe', 'uuc':'phe',
				'uua':'leu', 'uug': 'leu', 'cuu':'leu', 'cuc':'leu', 'cua':'leu', 'cug':'leu',
				'auu':'ile', 'auc':'ile', 'aua':'ile',
				'aug':'met',
				'guu':'val', 'guc':'val', 'gua':'val', 'gug':'val',
				'ucu':'ser', 'ucc':'ser', 'uca':'ser', 'ucg':'ser', 'agu':'ser', 'agc':'ser',
				'ccu':'pro', 'ccc':'pro', 'cca':'pro', 'ccg':'pro',
				'acu':'thr', 'acc':'thr', 'aca':'thr', 'acg':'thr',
				'gcu':'ala', 'gcc':'ala', 'gca':'ala', 'gcg':'ala',
				'uau':'tyr', 'uac':'tyr',
				'cau':'his', 'cac':'his',
				'caa':'gln', 'cag':'gln',
				'aau':'asn', 'aac':'asn',
				'aaa':'lys', 'aag':'lys',
				'gau':'asp', 'gac':'asp',
				'gaa':'glu', 'gag':'glu',
				'ugu':'cys', 'ugc':'cys',
				'ugg':'trp',
				'cgu':'arg', 'cgc':'arg', 'cga':'arg', 'cgg':'arg', 'aga':'arg', 'agg':'arg',
				'ggu':'gly', 'ggc':'gly', 'gga':'gly', 'ggg':'gly',
				'uaa':'stop', 'uag':'stop', 'uga':'stop'}

aa_to_codons = {'phe':['uuu', 'uuc'],
				'leu':['uua', 'uug', 'cuu', 'cuc', 'cua', 'cug'],
				'ile':['auu', 'auc', 'aua'],
				'met':['aug'],
				'val':['guu', 'guc', 'gua', 'gug'],
				'ser':['ucu', 'ucc', 'uca', 'ucg', 'agu', 'agc'],
				'pro':['ccu', 'ccc', 'cca', 'ccg'],
				'thr':['acu', 'acc', 'aca', 'acg'],
				'ala':['gcu', 'gcc', 'gca', 'gcg'],
				'tyr':['uau', 'uac'],
				'his':['cau', 'cac'],
				'gln':['caa', 'cag'],
				'asn':['aau', 'aac'],
				'lys':['aaa', 'aag'],
				'asp':['gau', 'gac'],
				'glu':['gaa', 'gag'],
				'cys':['ugu', 'ugc'],
				'trp':['ugg'],
				'arg':['cgu', 'cgc', 'cga', 'cgg', 'aga', 'agg'],
				'gly':['ggu', 'ggc', 'gga', 'ggg'],
				'stop':['uaa', 'uag', 'uga']}



### parameter setup. you need to make sure everything is set how you like until you get to a comment saying you are good to go. ###

# number of sequences to generate
num = 1

# fractional nucleotide content threshold
thresh = 0.01

# fractional codon content threshold
codon_thresh = 0.1

# number of generations of mutants
num_its = 10

# number of mutants per generation (set to the number of CPUs over which the job is parallelized)
num_mts = cpu_count()

# temperature at which you want to evaluate structure in C
my_temperature = 25

# salt concentration at which you want to evaluate structure in M
my_salt = 0.15

#######################



### import sequence, calculate relevant parameters, and determine how much of the CDS should mutate ###

# import CLN3 DNA sequence and turn it into an RNA sequence
# seq_CLN3 below is WT CLN3 with a single g from the T7 promoter sequence on the 5' end (sequence from Stormo. Differs slightly from Wil's sequence at the ends). the first 34 nts are the forward primer region (minus the previous 17 nts. of the T7 promoter which are in the DNA sequence), the last 24 are the reverse primer region
T7_promoter_seq = 'taatacgactcactatag'

# the transcribed RNA will start at the last 'g' of the T7 sequence
seq_CLN3 = 'gggagagtctgcataccaaagatcagccgcttgcattaaaggggacgaaccggggctcttatccttagcatcgtctcttgtccacacctcgttgacctgcagacacagcacaaaccctgcataattaatagtaatcattgtcatctccagctgggctgttaatatctcatacccgaacacctttgcatattatacacatattcgtcatggactctacaaaactctcatgcgataaggtttcgctgctacaactggcctcaatcaggaggtctgtgtgggacagtaaggcatcccatccccggttaatacacatggagatggttgcgcaccaatctgcctgccaggagtacagcattgaaatcctcaagcatctgattgatctcgagaatcagacccggtcgtcatggactagcttccagtcccagccggaacttaccgtggagatgcgcactttgattttcgactttatcatgagctgccacactcgcttgggactttcctcctcgacactcttcttatgctacaacatcattgatcggtactgctccaagatcattgttaaatcacccacatatcagctactagggcttaccgctctttggctggcgtccaagttcgcagacaaaaagccccgaataccgagcctgcagagcctctgctgccaccagcacacgaaacagcagttcaaggaaatggagctgcacatcctcaagagccttaactggtctgtgtgctctgctccgagtcacgattcgttcgtggatatcctcctgaaaaccaagatagccaatctcagcttcaagcgcctcaatctaaacgatttaaagtatggagcaacgattctttgcgagctatcctgctttgacccagcactgaactacaattacaactccagcgccattgccttggcaagcgttacagttataacctgcgcactccgactcgctgagctctccgagttcatagattgcaggcgatgtactactgacaaaaatctcattgtcatctgcaaccagcttctctgtctactagcctgcgaggacaacttcccgtccagctttaacctcaagtacgcttccgagggcggcacgctccactccaaccccattatggcccgtctgttcgcttattaccgccggttagctgatgagaaaaaacgttcgtggcgtgatgcaggcactcgcgtgggctcgccatgtgcaggctcagcaccggccagtgctgccggcggctcccccgatatccgcattggcggcgacacgcccccgggctctgttccgccttccgctctgggcccgcttgccccgcatatgccgacaatcaagacttttgtgcctcccacaccaactactccgagcaactcatcgcgcactcagctgtcgctttgtgccaagccccatacgctacccgcgcctgtgtccgtcgcagcgtcggcgcgcgcaaaaggcactgcacatcagcacacgcctccggtccagaaccccgcgcacttgctgcatactgcgcaatctaagcgcgccgcctcggccatggaccttgagttcttcgacatggatcatgccctggtcaagaaactacgctagcatac'
	
# CLN3 coding sequence (from Wil)
CLN3_CDS = 'atggactctacaaaactctcatgcgataaggtttcgctgctacaactggcctcaatcaggaggtctgtgtgggacagtaaggcatcccatccccggttaatacacatggagatggttgcgcaccaatctgcctgccaggagtacagcattgaaatcctcaagcatctgattgatctcgagaatcagacccggtcgtcatggactagcttccagtcccagccggaacttaccgtggagatgcgcactttgattttcgactttatcatgagctgccacactcgcttgggactttcctcctcgacactcttcttatgctacaacatcattgatcggtactgctccaagatcattgttaaatcacccacatatcagctactagggcttaccgctctttggctggcgtccaagttcgcagacaaaaagccccgaataccgagcctgcagagcctctgctgccaccagcacacgaaacagcagttcaaggaaatggagctgcacatcctcaagagccttaactggtctgtgtgctctgctccgagtcacgattcgttcgtggatatcctcctgaaaaccaagatagccaatctcagcttcaagcgcctcaatctaaacgatttaaagtatggagcaacgattctttgcgagctatcctgctttgacccagcactgaactacaattacaactccagcgccattgccttggcaagcgttacagttataacctgcgcactccgactcgctgagctctccgagttcatagattgcaggcgatgtactactgacaaaaatctcattgtcatctgcaaccagcttctctgtctactagcctgcgaggacaacttcccgtccagctttaacctcaagtacgcttccgagggcggcacgctccactccaaccccattatggcccgtctgttcgcttattaccgccggttagctgatgagaaaaaacgttcgtggcgtgatgcaggcactcgcgtgggctcgccatgtgcaggctcagcaccggccagtgctgccggcggctcccccgatatccgcattggcggcgacacgcccccgggctctgttccgccttccgctctgggcccgcttgccccgcatatgccgacaatcaagacttttgtgcctcccacaccaactactccgagcaactcatcgcgcactcagctgtcgctttgtgccaagccccatacgctacccgcgcctgtgtccgtcgcagcgtcggcgcgcgcaaaaggcactgcacatcagcacacgcctccggtccagaaccccgcgcacttgctgcatactgcgcaatctaagcgcgccgcctcggccatggaccttgagttcttcgacatggatcatgccctggtcaagaaactacgc'

# find indices in seq_CLN3 of beginning and end of CLN3 coding sequence
cds_start_ind = seq_CLN3.index(CLN3_CDS) # should be 206
cds_end_ind = cds_start_ind + len(CLN3_CDS) # should be 1580

# turn CLN3 DNA sequence into an RNA sequence
seq_CLN3_list = list(seq_CLN3)
seq = list(map(lambda item: item.replace('t', 'u'), seq_CLN3_list))

# compute aa sequence of the CLN3 protein coded for by the coding sequence
CLN3_RNA_CDS = seq[cds_start_ind:cds_end_ind]
CLN3_RNA_CDS = ''.join(CLN3_RNA_CDS)
CLN3_aa = []
for k in range(0, len(CLN3_RNA_CDS), 3):
	cur_codon = CLN3_RNA_CDS[k:k+3]
	cur_aa = codons_to_aa[cur_codon]
	CLN3_aa.append(cur_aa)

# count occurences of each codon within CLN3
CLN3_codon_count = dict.fromkeys(codons_to_aa.keys(), 0)
CLN3_RNA_CDS = seq[cds_start_ind:cds_end_ind]
CLN3_RNA_CDS = ''.join(CLN3_RNA_CDS)
CLN3_aa = []
for k in range(0, len(CLN3_RNA_CDS), 3):
	cur_codon = CLN3_RNA_CDS[k:k+3]
	CLN3_codon_count[cur_codon] += 1
	cur_aa = codons_to_aa[cur_codon]
	CLN3_aa.append(cur_aa)

# count fraction of codon usage for each residue
CLN3_codon_perc = dict.fromkeys(codons_to_aa.keys(), 0)
for codon in CLN3_codon_count.keys():
	cur_count = CLN3_codon_count[codon]
	cur_res = codons_to_aa[codon]
	all_codons = aa_to_codons[cur_res]
	total_count = 0
	for other_codons in all_codons:
		total_count += CLN3_codon_count[other_codons]
	if total_count > 0:
		cur_perc = float(cur_count)/float(total_count)
	else:
		cur_perc = 0
	CLN3_codon_perc[codon] = cur_perc

# nt content
g_frac = seq.count('g')/len(seq)
u_frac = seq.count('u')/len(seq)
a_frac = seq.count('a')/len(seq)
c_frac = seq.count('c')/len(seq)

# Whi3 binding sites
whi3_sites = [m.start() for m in re.finditer('tgcat', seq_CLN3)]


#*** set indices for how much of the coding sequence should mutate ***#
mut_start = 0
mut_end = len(CLN3_aa) - 6
#*********************************************************************#


# define RNA folding function
def rnaStruc(seq_array, l):
	cur_seq = ''.join(seq_array[l])
	md = RNA.md()
	md.temperature = my_temperature
	md.salt = my_salt
	fc_cur = RNA.fold_compound(cur_seq, md)
	(mfe_struc_cur, mfe_cur) = fc_cur.mfe()
	return mfe_struc_cur, mfe_cur

##########################################





# you are good to go now :)





# run whole scheme num times and save output of each run
final_list = list()

for ii in range(num):

	# store min mfe for each iteration and plot
	mfe_time_series = []
	generations = []

	# for later use
	nts_array = np.tile(nts, (num_mts, 1))

	# fold WT CLN3
	seq_str = ''.join(seq)
	md = RNA.md()
	md.temperature = my_temperature
	fc_cur = RNA.fold_compound(seq_str, md)
	(ss, mfe) = fc_cur.mfe()

	# initialize global max mfe and corresponding sequence and structure
	global_max_mfe = mfe
	global_max_seq = seq_str
	global_max_ss = ss

	mfe_time_series.append(mfe)
	generations.append(1)

	# loop through evolution procedure for given number of iterations
	for i in range(num_its):

		print("current generation: " + str(i+1))

		# randomly select number of codons within CDS to mutate
		num_codons = int(np.ceil(np.random.uniform(5, 50)))

		print("no. mutant codons: " + str(num_codons))

		if (i == 0):
			prev_mfe = mfe
			print(prev_mfe)

		# make seq into an array
		seq_array = np.tile(seq, (num_mts, 1))

		# current storage vector for the mfe
		ss_cur = [[]] * num_mts
		mfe_cur = np.ones(num_mts)


		### make mutants of previous sequence ###
		# make synonomous mutations within the CDS, except the last 18 aa since they are part of the 3' primer complement region
		rng = np.random.default_rng()
		mut_codon_inds = rng.integers(mut_start, mut_end, size=(num_mts, num_codons))

		# mutate nts in seq_array using codon substitutions
		for j in range(num_mts):
			# synonomous mutations within the CDS
			for jj in range(num_codons):
				cur_mut_codon_ind = mut_codon_inds[j,jj]
				cur_aa = CLN3_aa[cur_mut_codon_ind]
				cur_codon_list = aa_to_codons[cur_aa]
				## replace this codon with probability corresponding to codon usage in WT CLN3 ##
				# build corresponding list of cumulative probabilities for the current codon list
				cur_codon_probs = []
				for kk in cur_codon_list:
					cur_prob = CLN3_codon_perc[kk]
					cur_codon_probs.append(cur_prob)
				# turn these into cumulative probabilities
				cur_codon_cum_probs = np.cumsum(cur_codon_probs)
				# for a uniform random number between 0 and 1, the codon to use will be the one corresponding to the index whose value is the smallest cumulative probability in the list than is bigger than the random number
				randnum = np.random.uniform()
				my_bool = randnum < cur_codon_cum_probs
				my_where = np.where(my_bool == True)
				codon_ind = my_where[0][0]
				new_codon = cur_codon_list[codon_ind]
				new_nt_ind = cur_mut_codon_ind*3 + cds_start_ind
				seq_array[j][new_nt_ind] = new_codon[0]
				seq_array[j][new_nt_ind+1] = new_codon[1]
				seq_array[j][new_nt_ind+2] = new_codon[2]


		# calculate minimum free energy of each sequence and choose the sequence with the lowest one to continue to the next iteration
		out = Parallel(n_jobs=-1)(delayed(rnaStruc)(seq_array, l) for l in range(num_mts))

		for j in range(num_mts):
			ss_cur[j] = out[j][0]
			mfe_cur[j] = out[j][1]

		# filter out sequences that change the nt content from the original beyond the threhold, 
		# add or delete Whi3 binding sites, 
		# or change the fractional codon usage beyond the threshold

		nt_filter = np.ones(num_mts)
		whi3_filter = np.ones(num_mts)
		codon_filter = np.ones(num_mts)

		for j in range(num_mts):
			seq_cur = seq_array[j]
			seq_cur = ''.join(seq_cur)

			# nt content filter
			g_content = seq_cur.count('g')/len(seq)
			g_filter = abs(g_content-g_frac) < thresh
			c_content = seq_cur.count('c')/len(seq)
			c_filter = abs(c_content-c_frac) < thresh
			a_content = seq_cur.count('a')/len(seq)
			a_filter = abs(a_content-a_frac) < thresh
			u_content = seq_cur.count('u')/len(seq)
			u_filter = abs(u_content-u_frac) < thresh
			nt_filter[j] = g_filter & c_filter & a_filter & u_filter

			# Whi3 binding site filter
			whi3_sites_cur = [m.start() for m in re.finditer('ugcau', seq_cur)]
			whi3_filter[j] = whi3_sites == whi3_sites_cur

			# codon usage filter
			# count occurences of each codon within mutant CLN3 seqs
			CLN3_codon_count_cur = dict.fromkeys(codons_to_aa.keys(), 0)
			CLN3_RNA_CDS_cur = seq_cur[cds_start_ind:cds_end_ind]
			CLN3_RNA_CDS_cur = ''.join(CLN3_RNA_CDS_cur)
			for k in range(0, len(CLN3_RNA_CDS_cur), 3):
				cur_codon = CLN3_RNA_CDS_cur[k:k+3]
				CLN3_codon_count_cur[cur_codon] += 1

			# count fraction of codon usage for each residue
			CLN3_codon_perc_cur = dict.fromkeys(codons_to_aa.keys(), 0)
			for codon in CLN3_codon_count_cur.keys():
				cur_count = CLN3_codon_count_cur[codon]
				cur_res = codons_to_aa[codon]
				all_codons = aa_to_codons[cur_res]
				total_count = 0
				for other_codons in all_codons:
					total_count += CLN3_codon_count_cur[other_codons]
				if total_count > 0:
					cur_perc = float(cur_count)/float(total_count)
				else:
					cur_perc = 0
				CLN3_codon_perc_cur[codon] = cur_perc

			# compare the percentages of this sequence with the reference sequence and make sure each codon is within codon_thresh of the original
			diffs = np.abs(np.subtract(list(CLN3_codon_perc.values()), list(CLN3_codon_perc_cur.values())))
			codon_filter[j] = all(diffs < codon_thresh)


		# use filters above to select best candidate
		nt_filter = np.array(nt_filter, dtype=bool)
		whi3_filter = np.array(whi3_filter, dtype=bool)
		codon_filter = np.array(codon_filter, dtype=bool)
		mfe_cur[~nt_filter] = -10000
		mfe_cur[~whi3_filter] = -10000
		mfe_cur[~codon_filter] = -10000

		max_mfe = max(mfe_cur)
		max_mfe_ind = np.argmax(mfe_cur)

		# metroplis criteria-type section
		if (max_mfe > prev_mfe):
			seq = seq_array[max_mfe_ind]
			ss = ss_cur[max_mfe_ind]
			print(max_mfe)
			prev_mfe = max_mfe
		else:
			# accept it with metropolis criteria
			diff = abs(max_mfe - prev_mfe)
			prob = np.exp(-diff)
			randnum = np.random.uniform()
			if randnum < prob:
				print('ok...')
				seq = seq_array[max_mfe_ind]
				ss = ss_cur[max_mfe_ind]
				print(max_mfe)
				prev_mfe = max_mfe
			else:
				print('none')
				print(prev_mfe)


		# save global maximum
		if prev_mfe > global_max_mfe:
			global_max_mfe = prev_mfe
			global_max_seq = seq
			global_max_ss = ss

		# make sure new sequence still has same aa code as original
		new_CLN3_aa = []
		new_CLN3_CDS = seq[cds_start_ind:cds_end_ind]
		new_CLN3_CDS = ''.join(new_CLN3_CDS)
		for k in range(0, len(CLN3_RNA_CDS), 3):
			cur_codon = new_CLN3_CDS[k:k+3]
			cur_aa = codons_to_aa[cur_codon]
			new_CLN3_aa.append(cur_aa)
		ok_seq = CLN3_aa == new_CLN3_aa
		print('aa seq ok?: ' + str(ok_seq))

		# store new mfe and generation
		mfe_time_series.append(prev_mfe)
		generations.append(i+2)


	# plot mfe over time
	fig, ax = plt.subplots()
	plt.plot(generations, mfe_time_series, c='k')
	plt.xlabel('generation', fontsize=20)
	plt.ylabel('minimum free energy (kcal/mol)', fontsize=20)
	ax.set_box_aspect(1)
	savename = 'evolve_CLN3_unstructured_' + str(ii+1) + '.pdf'
	plt.savefig(savename, bbox_inches='tight')
	plt.close()

	# print out best sequence with its corresponding mfe and ss
	final_mfe = global_max_mfe
	final_seq = ''.join(global_max_seq)
	final_ss = global_max_ss

	# convert final RNA sequence into the corresponding DNA sequence with the T7 promoter on the 5' end
	dna_seq = 'taatacgactcactata' + final_seq.replace('u', 't')

	print(ii)
	print(final_mfe)
	print(final_seq)
	print(final_ss)
	print(dna_seq)

	# save min mfe and corresponding sequence and secondary structure
	parts = [final_mfe, final_seq, final_ss, dna_seq]
	final_list.append(parts)


# write out final dataset
with open('evolve_CLN3_unstructured_sequences.csv', 'w') as f:
	wr = csv.writer(f)
	wr.writerows(final_list)


# print how long entire job took
t1 = time.time()
total = t1-t0
print('total time: ', str(total))



