// This is the second step in an analysis pipeline that analyzes in vitro phase separation assays while accounting for interfaces caused by convolution with the point spread function. This script opens the original microscopy images and their corresponding '*binary-centroids.png' files and uses MorphoLibJ to create ROIs corresponding to the centroids (grows disks with radius 2 pixels). This ROI image is multiplied by the original z-stack in each channel to isolate only the dense phase signal in each droplet. An Otsu threshold is set and analyze particles is run to extract mean intensities for each droplet and centroids. Finally, a second python script associates the centroids of the original measured areas (after the watershed operation) and plots area vs dense phase conc to extract the width of the interface.



input = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/phase_sep_assays/980/1uM_50nM/2023-07-27/images/";
input2 = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/phase_sep_assays/980/1uM_50nM/2023-07-27/output1/";
output = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/phase_sep_assays/980/1uM_50nM/2023-07-27/output2/";

setBatchMode(true);
list = getFileList(input);
for (i = 0; i < list.length; i++)
    getBlobStats(input, output, list[i]);
setBatchMode(false);


function getBlobStats(input, output, filename) {

	/// first for protein ///

	//open current file
	run("Bio-Formats", "open=" + input + filename);

	// define variables for slice logic
	currentarea = 0;
	maxarea = 0;
	myslice = 0;

	// loop through middle three slices in the zstack
	for (slice = 3; slice <= 5; slice++) {

		Stack.setSlice(slice);

		// check desired channel for z-slice with largest total segmented area
		desired_channel = "1";
		good = 0;
		Stack.setChannel(desired_channel);

    	// duplicate current image to allow for conversion to binary after thresholding,
    	// need duplicate so that I can preserve the original and use the mask from the 
    	// duplicate but still have intensities from the original

		run("Duplicate...", "title=1 slices=slice channels=" +desired_channel);
		dupname = "1";
		selectWindow(filename);
		run("Duplicate...", "title=2 slices=slice channels=" +desired_channel);
		dupname2 = "2";

		selectWindow(dupname2);
		setAutoThreshold("Moments dark");
		setOption("BlackBackground", true);
		run("Convert to Mask");
	
		// set measurements for analyze particles and redirect to first duplicate with intact intensities
		run("Set Measurements...", "area mean centroid shape limit decimal=3 redirect=" +dupname);

		//makeRectangle(683, 683, 683, 683);

		run("Analyze Particles...", "size=0-Infinity pixel display exclude slice");

		if (nResults() > 0 && isOpen("Results")) {
			if (columnLabelList ("Area") >= 0) {
				currentarea = sumColumnTab ("Area");
			}
			else {
				exit ("No \"Area\" measurements in this Result Table");
			}
		}

		// check if this slice is a good candidate
		if (isOpen("Results") && nResults() < 1000) {
			good = 1;
		}

		// check if this slice is good and if the current area is the biggest yet
		if (good && currentarea > maxarea) {
			maxarea = currentarea;
			myslice = slice;
		}

		if (isOpen("Results")) { 
         		selectWindow("Results"); 
         		run("Close"); 
    		} 

    	// close duplicate window
    	selectWindow(dupname);
    	run("Close");
    	selectWindow(dupname2);
    	run("Close");
    	selectWindow(filename);

    }

    // continue analysis with identified slice

	// create several duplicates of this template channel for later use
	Stack.setSlice(myslice);
	Stack.setChannel(desired_channel);
	run("Duplicate...", "title=1 slices=slice channels=" +desired_channel);
	dupname1 = "1";

	// open binary-centroids file
	centroid_name = File.nameWithoutExtension;
	centroid_name = centroid_name + "_binary-centroids.png";
	open(input2 + centroid_name);

	// dilate centroids into desired ROI shape
	run("Morphological Filters", "operation=Dilation element=Disk radius=2");
	ROI_name = File.nameWithoutExtension;
	ROI_name = ROI_name + "-Dilation";

	// multiply ROIs by protein channel
	run("Subtract...", "value=254");
	imageCalculator("Multiply create", filename, ROI_name);

	// threshold resulting image and analyze particles to get mean intensity and centroids
	setAutoThreshold("Otsu dark");
	setOption("BlackBackground", true);
	run("Convert to Mask");

	//set measurements for analyze particles
	run("Set Measurements...", "mean centroid limit redirect=1 decimal=3");

	// analyze them
	run("Analyze Particles...", "size=0-Infinity pixel display exclude");

	// save the intensity and centroids for the protein channel
	name = File.nameWithoutExtension;
	selectWindow("Results");
	saveAs("Results", output + name + "_protein_intensities.csv");

	selectWindow("Results");
	run("Close");

    close("*");
    run("Close All");


    /// now for RNA ///

    //open current file
	run("Bio-Formats", "open=" + input + filename);

	// split the channels
	run("Split Channels");
	C2 = "C2-" + filename;
	selectWindow(C2);
	Stack.setSlice(myslice);
	
    // create several duplicates of this template channel for later use
	run("Duplicate...", "title=2 slices=slice");

	// open binary-centroids file
	centroid_name = File.nameWithoutExtension;
	centroid_name = centroid_name + "_binary-centroids.png";
	open(input2 + centroid_name);

	// dilate centroids into desired ROI shape
	run("Morphological Filters", "operation=Dilation element=Disk radius=2");
	ROI_name = File.nameWithoutExtension;
	ROI_name = ROI_name + "-Dilation";

	// multiply ROIs by protein channel
	run("Subtract...", "value=254");
	imageCalculator("Multiply create", C2, ROI_name);

	// threshold resulting image and analyze particles to get mean intensity and centroids
	setAutoThreshold("Otsu dark");
	setOption("BlackBackground", true);
	run("Convert to Mask");

	//set measurements for analyze particles
	run("Set Measurements...", "mean centroid limit redirect=2 decimal=3");

	// analyze them
	run("Analyze Particles...", "size=0-Infinity pixel display exclude");

	// save the intensity and centroids for the protein channel
	name = File.nameWithoutExtension;
	selectWindow("Results");
	saveAs("Results", output + name + "_RNA_intensities.csv");

	selectWindow("Results");
	run("Close");

    close("*");
    run("Close All");
   
}



// function returning the number of the column which name is contained in kind. return -1 if doesn't exists
function columnLabelList (kind) {

	columnNumber=-1;
	if (nResults() > 0 && isOpen("Results")) {
		selectWindow("Results");
   		results = getInfo();
   		lines = split(results, "\n");
  		headings = lines[0];
		titlesofcolumns = split(headings, ",\t");
		for (a=0; a<titlesofcolumns.length; a++) {if (titlesofcolumns[a] == kind) columnNumber=a;}
	}
	return columnNumber;
}



// function getting the sum of the value from the column name contained in kind
function sumColumnTab (kind) {
	sum = 0;
	if (columnLabelList (kind) >=0) {
		for (a=0; a<nResults(); a++) {
			sum = sum + getResult(kind,a);
		}
	return sum;
}

