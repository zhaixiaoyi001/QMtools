#!/bin/bash

# 创建trash文件夹（如果不存在）
mkdir -p trash

# 提取第一个虚频的函数
get_imag_freq() {
    awk '
    /Frequencies|虚频/ {
        for(i=1; i<=NF; i++) {
            if($i ~ /^-[0-9]+\.[0-9]+/) {
                gsub(/[^0-9\.\-]/, "", $i)
                print $i
                exit
            }
        }
    }
    ' "$1"
}

# 遍历所有TS*-1.log文件
for file1 in TS*-1.log; do
    # 检查文件是否存在
    [ -f "$file1" ] || continue
    
    # 获取对应的-2文件
    file2="${file1%-1.log}-2.log"
    
    # 检查对应的-2文件是否存在
    [ -f "$file2" ] || continue
    
    # 提取两个文件的虚频
    freq1=$(get_imag_freq "$file1")
    freq2=$(get_imag_freq "$file2")
    
    # 检查两个文件是否都有虚频
    if [ -n "$freq1" ] && [ -n "$freq2" ]; then
        echo "发现文件对:"
        echo "  $file1: 虚频 = $freq1 cm⁻¹"
        echo "  $file2: 虚频 = $freq2 cm⁻¹"
        
        # 比较虚频大小
        if (( $(echo "$freq1 < $freq2" | bc -l) )); then
            # freq1更小（更负），保留file1，移动file2
            echo "→ 保留 $file1，移动 $file2 到 trash"
            mv "$file2" trash/
        elif (( $(echo "$freq1 > $freq2" | bc -l) )); then
            # freq2更小（更负），保留file2，移动file1
            echo "→ 保留 $file2，移动 $file1 到 trash"
            mv "$file1" trash/
        else
            # 虚频相同，默认移动-2文件
            echo "→ 虚频相同，保留 $file1，移动 $file2 到 trash"
            mv "$file2" trash/
        fi
        echo ""
    else
        # 提示哪些文件缺少虚频
        [ -z "$freq1" ] && echo "跳过: $file1 未检测到虚频"
        [ -z "$freq2" ] && echo "跳过: $file2 未检测到虚频"
    fi
done

echo "文件整理完成！"
