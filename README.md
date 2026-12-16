# Summary
This program is a Reference Based PCR Duplicate Removal tool. That is, given a *sorted* sam file of uniquely mapped reads, it removes all PCR duplicates, retaining only a single copy of each read which is output to a new file. The program is designed for single-end, not paired-end, sequencing data and also takes in a newline-delimited text file for all unique molecular identifiers (UMIs). 

# File Organization
**scripts/** : all python and slurm scripts created for tool

**unit_tests/** : folder with additional testing input and output files as well as a breakdown of edge cases being tested

STL96.txt: newline-delimited text file with 96 UMIs

pseudocode.txt: pseudocode python script outline prior to writing code

lab_notebook.md: lab notebook for program

test.sam: actual sam file with headers included for testing. Some reads in this were used to comprise a smaller testing file in unit_tests/
