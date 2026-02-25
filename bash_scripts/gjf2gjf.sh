#!/bin/bash
icc=0 
nfile=`ls *.gjf|wc -l`  
for inf in *.gjf  
do
((icc++)) 
echo Converting $inf to ${inf//gjf/gjf} ... \($icc of $nfile\)  
Multiwfn_noGUI $inf << EOF > /dev/null
100  
2   
10  
${inf//gjf/gjf}  
0  
q  
EOF
done
