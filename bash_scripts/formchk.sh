#!/bin/bash
icc=0 
nfile=`ls *.chk|wc -l`  
for inf in *.chk  
do
((icc++)) 
echo Converting $inf to ${inf//chk/fchk} ... \($icc of $nfile\)  
formchk $inf
done

