#!/bin/bash

files=( *.gjf )
file_count=${#files[@]}

folders=12
group_size=50

for i in {1..12}; do
	mkdir -p "$i"
done

for ((i=0; i<file_count; i++)); do
	group_index=$((i / group_size))
	if [ $group_index -ge $folders ]; then
		break
	fi
	mv -- "${files[i]}" "$((group_index+1))"
done

rmdir */
