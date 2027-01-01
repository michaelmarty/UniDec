# Importing data into UniDec

```{note}
This page was moved from the UniDec wiki and has not been updated yet. Some details may not match the current version.
```

**Special Note**: For each of these methods except copy/pasting (#3), once the data has been opened in UniDec, it creates a \<filename>_unidecfiles folder, which contains configuration settings, the raw data, and files for a range of other program outputs, including the deconvolved mass spectrum and peaks. You can easily reopen the file and pick up where you left off because these are autosaved while you process data. 

There are a variety of ways to import data:

1) Perhaps the easiest way is to have your data already saved in the **.mzml** file format. You can simply drag and drop these files directly into UniDec. You can also use the Open File button or menu item (Ctrl + O) to open the file. Note: [Proteowizard](http://proteowizard.sourceforge.net/) provides a good way to convert most data to mzML.

2) Another way is to first save your data as a text or CSV file of m/z (the first column) and intensity (the second column) values, which can then be dragged and dropped into UniDec or opened with Open File. Depending on the software you are using, converting the data to a text file requires different steps. For example, if you are using:

     **Bruker’s Data Analysis software** - You must first export your spectrum as “simple x-y ASCII”. This file can then 
                                           be opened directly in UniDec.

     **Thermo’s Qual Browser** -  You can right click your spectrum, click Export > Clipboard (Exact Mass), and paste this data into a text program such as notepad. 

     **Waters' MassLynx** -  From the Chromatogram window in MassLynx, select the region over which you would like to obtain a spectrum. In the Spectrum window, click Edit > Copy Spectrum List, and save this as a text file in notepad or another text editor.

3) From MassLynx and Qual Browser, you can quickly open data in UniDec by **copying the data to the clipboard** (see directions above) and then selecting File > Get Spectrum from Clipboard in UniDec. You can also use “Ctrl + G” as a keyboard shortcut to quickly paste the data into UniDec. **Note:** because the file location is lost in the clipboard, UniDec creates a temporary folder to save the deconvolution results, so you may have a hard time finding and reopening the results later. Copy/pasting the data into UniDec is useful for quick analysis (especially during data collection), but we recommend saving the files permanently for real data processing.

4) If you wish to **load Thermo data natively**, you will need to install the MSFileReader program from Thermo, which you can download after creating an account [here](https://thermo.flexnetoperations.com/control/thmo/login?nextURL=%2Fcontrol%2Fthmo%2Fdownload%3Felement%3D6306677). Note: You may need to run GUI_UniDec.exe in Administrator Mode for the first time after downloading MSFileReader, but this should only need to be done once. **Agilent data** should also open directly without any additional libraries, but you may need to run it in administrator mode first. 

5) If you wish to load Waters files natively, you will need to download the correct libraries from the Waters website by logging in at: [Interface.Waters.com](https://interface.waters.com). Once there, click the MassLynx icon, go to the Developers Area, and then SDKS. Find version 4.5 and save it. Open the file and then the x64 folder. Copy the two “.dll” files in this folder and paste into the UniDec directory. You can now open Waters files directly in UniDec.
