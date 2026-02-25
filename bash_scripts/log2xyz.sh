#!/bin/bash
icc=0 
nfile=`ls *.log|wc -l`  
for inf in *.log  
do
((icc++)) 
echo Converting $inf to ${inf//log/xyz} ... \($icc of $nfile\)  
Multiwfn_noGUI $inf << EOF > /dev/null
100  
2   
2  
${inf//log/xyz}  
0  
q  
EOF
done
