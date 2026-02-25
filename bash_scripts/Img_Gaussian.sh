#!/bin/bash

# 创建必要的文件夹
mkdir -p trash
mkdir -p Img

# 遍历所有.log文件
for file in *.log; do
    # 检查文件是否存在
    [ -f "$file" ] || continue
    
    # 检查是否含有虚频（负频率）
    has_imag_freq=$(grep -cE '(Frequencies|虚频).*-[0-9]+\.[0-9]+' "$file")
    
    # 情况1：文件名以TS开头但不含有虚频
    if [[ "$file" == TS* ]]; then
        if [ "$has_imag_freq" -eq 0 ]; then
            echo "移动到 trash: $file (TS文件不含虚频)"
            mv "$file" trash/
        fi
    # 情况2：文件名不以TS开头但含有虚频
    else
        if [ "$has_imag_freq" -gt 0 ]; then
            echo "移动到 Img: $file (非TS文件含有虚频)"
            mv "$file" Img/
        fi
    fi
done

echo "文件整理完成！"
