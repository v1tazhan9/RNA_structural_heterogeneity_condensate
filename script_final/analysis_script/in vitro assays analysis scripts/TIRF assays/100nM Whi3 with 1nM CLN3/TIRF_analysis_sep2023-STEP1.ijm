// This is the first step in an analysis pipeline that analyzes TIRF images of RNA and protein in the same manner as the analysis that accounts for large interfaces in the phase separation assays. First, a threshold is set in the RNA channel. Analyze particles is run and areas are extracted. The watershed operation is performed. Analyze particles is run again and areas and centroids are extracted, and centroids are saved as a .csv file. The python script 'images_from_centroids.py' is then run and created a binary image corresponding to the centroids. A second FIJI script then opens this binary file, uses MorphoLibJ to create ROIs corresponding to the centroids (grows disks with radius 2 pixels). This ROI image is multiplied by the original image in each channel to isolate only the dense phase signal in each droplet. An Otsu threshold is set and analyze particles is run to extract mean intensities for each droplet and centroids. Finally, a second python script associates the centroids of the original measured areas (after the watershed operation) and plots area vs dense phase conc to extract the width of the interface.



input = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/TIRF/whi3_cln3_TIRF_3-31-23/microscopy_files/100nM/";
output = "/Users/ianseim/Desktop/RNA_structure_project/modern_things/TIRF/whi3_cln3_TIRF_3-31-23/output1/";

setBatchMode(true);
list = getFileList(input);
for (i = 0; i < list.length; i++)
    getBlobStats(input, output, list[i]);
setBatchMode(false);


function getBlobStats(input, output, filename) {

	//open current file
	run("Bio-Formats", "open=" + input + filename);

    // split the channels
    max_window = filename;
    selectWindow(max_window);
    run("Split Channels");
    max_window_c1 = "C1-" + max_window;
    max_window_c2 = "C2-" + max_window;

    // choose channel on which to segment
    desired_channel = "2";

    // if desired_channel is 2
    if (desired_channel == "2") {

    	// create several duplicates of this template channel for later use
    	selectWindow(max_window_c2);
		run("Duplicate...", "title=1");
		dupname1 = "1";
		selectWindow(max_window_c2);
		run("Duplicate...", "title=2");
		dupname2 = "2";

		selectWindow(dupname1);
		setAutoThreshold("Otsu dark");
		setOption("BlackBackground", true);
		run("Convert to Mask");
	
		//set measurements for analyze particles
		run("Set Measurements...", "area limit redirect=None decimal=3");

		// analyze them
		run("Analyze Particles...", "size=5-Infinity pixel display exclude");

		// save the areas
		name = File.nameWithoutExtension;
		selectWindow("Results");
		saveAs("Results", output + name + "_areas-only.csv");

		if (isOpen("Results")) { 
		selectWindow("Results"); 
       	 	run("Close");
    	} 


    	// run watershed operation
    	selectWindow(dupname2);
    	setAutoThreshold("Otsu dark");
		setOption("BlackBackground", true);
		run("Convert to Mask");
		run("Watershed");

		// set measurements to extract areas and centroids
		run("Set Measurements...", "area centroid limit redirect=None decimal=3");

		// analyze particles
		run("Analyze Particles...", "size=5-Infinity pixel display exclude");

		// save the post-watershed area and centroid info

    	selectWindow("Results");
    	saveAs("Results", output + name + "_areas-centroids.csv");

    	if (isOpen("Results")) { 
		selectWindow("Results"); 
       	 	run("Close");
    	}

    	// close duplicate windows
    	selectWindow(dupname1);
    	run("Close");
    	selectWindow(dupname2);
    	run("Close");
    	//selectWindow(filename);
    	//run("Close");
    	selectWindow(max_window_c1);
    	run("Close");
    	selectWindow(max_window_c2);
    	run("Close");

    	}

}






