# create a binary image with white (255) pixels at centroids, and all else black (0)

import os
import numpy as np
import csv
import cv2

os.chdir('output1')

files = os.listdir('.')
files = [file for file in files if 'centroids.csv' in file]

for file in files:

	ind = 0
	x = []
	y = []
	with open(file, encoding='utf-8-sig') as f:
		cur = csv.reader(f)
		for row in cur:
			ind += 1
			if ind > 1:
				x.append(int(round(float(row[2]) * 9.090909, 0))-1)
				y.append(int(round(float(row[3]) * 9.090909, 0))-1)

	# create a 1200 x 1200 pixel image. first dimension indexes rows, second indexes columns
	# in FIJI, x runs from 0 at left column to max at right column, y runs from 0 at top row
	# to max at bottom row
	img = np.zeros((1200, 1200, 3), dtype=np.uint8)
	img[y, x] = 255
	savename = file.split('_')[0] + "_" + file.split('_')[1] + "_" + file.split('_')[2] + "_" + file.split('_')[3] + "_" + file.split('_')[4] + '_binary-centroids.png'
	cv2.imwrite(savename, img)




























'''
pixels = []
sub_pixels = []
for x_pixel in range(1, 1057):
	for y_pixel in range(1, 1057):
		if x_pixel in x:
			x_ind = x.index(x_pixel)
			if y_pixel == y[x_ind]:
				cur = [x_pixel, y_pixel, 255]
		else:
			cur = [x_pixel, y_pixel, 0]
		
		sub_pixels.append(cur)
	pixels.append(sub_pixels)
	print(pixels)

pixel_array = np.array(pixels, dtype=np.uint8)
print(pixel_array)

new_image = Image.fromarray(pixel_array)
new_image.save('new.png')
'''










