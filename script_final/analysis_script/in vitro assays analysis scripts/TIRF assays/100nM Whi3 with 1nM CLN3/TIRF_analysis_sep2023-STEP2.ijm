// This is the second FIJI step in an analysis pipeline that analyzes TIRF in the same spirit as the phase separation assays accounting for large interfaces. This script opens the original microscopy images and their corresponding '*binary-centroids.png' files and uses MorphoLibJ to create ROIs corresponding to the centroids (grows disks with radius 2 pixels). This ROI image is multiplied by the original image in each channel to isolate only the dense phase signal in each droplet. An Otsu threshold is set and analyze particles is run to extract mean intensities for each droplet and centroids. Finally, a second python script associates the centroids of the original measured areas (after the watershed operation) and plots area vs dense phase conc to extract the width of the interface.



input = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/TIRF/whi3_cln3_TIRF_3-31-23/microscopy_files/100nM/";
input2 = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/TIRF/whi3_cln3_TIRF_3-31-23/output1/";
output = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/TIRF/whi3_cln3_TIRF_3-31-23/output2/";

setBatchMode(true);
list = getFileList(input);
for (i = 0; i < list.length; i++)
    getBlobStats(input, output, list[i]);
setBatchMode(false);


function getBlobStats(input, output, filename) {

	/// first for protein ///

	//open current file
	run("Bio-Formats", "open=" + input + filename);
	
    // split the channels
    run("Split Channels");
    C1 = "C1-" + filename;
    selectWindow(C1);
    run("Duplicate...", "title=1");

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
	imageCalculator("Multiply create", C1, ROI_name);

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
    run("Duplicate...", "title=2");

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




