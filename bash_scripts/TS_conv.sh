#!/bin/bash

icc=0
nfile=`ls *-ropt*.log|wc -l`
for inf in *-ropt*.log
do
((icc++))
echo Converting $inf to ${inf//log/gjf} ... \($icc of $nfile\)
Multiwfn_noGUI $inf << EOF > /dev/null
100
2
10
${inf//log/gjf}
0
q
EOF
done

shopt -s nullglob
files=(*-ropt*.gjf)

if [ ${#files[@]} -eq 0 ]; then
    echo "未找到匹配 *-ropt*.gjf 的文件"
    exit 0
fi

echo "找到 ${#files[@]} 个匹配文件，开始处理..."

for file in *-ropt*.gjf; do
    if [ -f "$file" ]; then
        if ! grep -q "^%nproc=48$" "$file" || ! grep -q "^%mem=192GB$" "$file"; then
                sed -i '2i\%nproc=48' "$file"
                sed -i '3i\%mem=192GB' "$file"
		sed -i '/%chk/d' "$file"
        fi
    fi
done

for file in "${files[@]}"; do
    # 生成新文件名
    new_file1=$(echo "$file" | sed 's/-ropt\(-[0-9]\+\)\?\.gjf$/-1.gjf/')
    new_file2=$(echo "$file" | sed 's/-ropt\(-[0-9]\+\)\?\.gjf$/-2.gjf/')
    
    cp -f "$file" "$new_file1"
    cp -f "$file" "$new_file2"
    
    rm "$file"
done


for file in TS*-opt*-1.gjf; do
	if [ -f "$file" ]; then
		sed -i "s/B3LYP\/6-31G\*/wB97XD\/def2SVP opt=(rcfc,TS,noeigen,recalc=5) freq guess=read/g" "$file"
		sed -i "1i%oldchk=${file//-1.gjf/.chk}" "$file"
		sed -i "1i%chk=${file//gjf/chk}" "$file"
	fi
done

for file in TS*-opt*-2.gjf; do
        if [ -f "$file" ]; then
		sed -i "s/B3LYP\/6-31G\*/wB97XD\/def2SVP opt=(rcfc,TS,noeigen,gdiis,recalc=5) freq guess=read/g" "$file"
		sed -i "1i%oldchk=${file//-2.gjf/.chk}" "$file"
		sed -i "1i%chk=${file//gjf/chk}" "$file"
        fi
done

