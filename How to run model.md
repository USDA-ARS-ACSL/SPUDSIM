

SPUDSIM has to be run from a command line. A "run" file is needed that will contain paths and filenames of the input files, so the command line prompt would be: "spudsim run.dat".  The "run.dat" file needs to be in the same directory as the \*.exe and .dll components of the model.



The "run" file contains paths to multiple input and output files.  In the "example\_data" folder, the run.dat file provides relative path to test data obtained from a potato field in 2024 in Nebraska. Below is the contents of the "run" file which includes location and name of 19 input files and 10 output files.  Many of the input files are standard and do not change unless new information is found in literature such as N mineralization rates, etc (e.g. BiologyDefault.bio, NitrogenDefault.sol). 



.\\paulman\_test2024\\Paulman\_2024h.wea

.\\paulman\_test2024\\FT\_07\_2024.tim

.\\paulman\_test2024\\BiologyDefault.bio

.\\paulman\_test2024\\Paulman\_2024.cli

.\\paulman\_test2024\\Paulman\_2024.nit

.\\paulman\_test2024\\NitrogenDefault.sol

.\\paulman\_test2024\\GasID.gas.gas

.\\paulman\_test2024\\NE\_Paulman\_BCm7.soi

.\\paulman\_test2024\\MulchGeo1.mul

.\\paulman\_test2024\\FT\_07\_2024.man

.\\paulman\_test2024\\FT\_07\_2024.irr

.\\paulman\_test2024\\FT\_07\_2024.drp

.\\paulman\_test2024\\WaterMovDefault.dat

.\\paulman\_test2024\\WaterBound.DAT

.\\paulman\_test2024\\FT\_07\_2024.ini

.\\paulman\_test2024\\scen2.var

.\\paulman\_test2024\\FT\_07\_2024.grd

.\\paulman\_test2024\\FT\_07\_2024correct.nod

.\\paulman\_test2024\\MassBl.dat

.\\paulman\_test2024\\FT\_07\_2024.g01

.\\paulman\_test2024\\FT\_07\_2024.g02

.\\paulman\_test2024\\FT\_07\_2024.G03

.\\paulman\_test2024\\FT\_07\_2024.G04

.\\paulman\_test2024\\FT\_07\_2024.G05

.\\paulman\_test2024\\FT\_07\_2024.G06

.\\paulman\_test2024\\FT\_07\_2024.G07

.\\paulman\_test2024\\MassBl.out

.\\paulman\_test2024\\MassBlRunOff.out

.\\paulman\_test2024\\MassBlMulch.out



In the examples, the run file is always prefixed with 'run' and has dat  as an extension, i.e., "RunDel06.dat". T



the .\\ is a relative path address and will tell the operating system to look for the run file in a subdirectory called paulman\_test2024. The model executable (exe file) is still called 2Dspudsim.exe and dll file is spudsim.dll 



There are 10 output file locations specified :



.\\paulman\_test2024\\FT\_07\_2024.g01

.\\paulman\_test2024\\FT\_07\_2024.g02

.\\paulman\_test2024\\FT\_07\_2024.G03

.\\paulman\_test2024\\FT\_07\_2024.G04

.\\paulman\_test2024\\FT\_07\_2024.G05

.\\paulman\_test2024\\FT\_07\_2024.G06

.\\paulman\_test2024\\FT\_07\_2024.G07

.\\paulman\_test2024\\MassBl.out

.\\paulman\_test2024\\MassBlRunOff.out

.\\paulman\_test2024\\MassBlMulch.out





I usually make a folder for each simulation and keep all the related files in that folder. One can put some files in other folders to reduce duplication, for example put all the grid files into a grid folder. Initially, I used to put all the related data in the same folder, for example the weather files in a weather folder or the variety files in a variety folder. Since the full file paths are specified in the run.dat file, the files can be located anywhere. 



We are working on user manual guides to provide better information.

