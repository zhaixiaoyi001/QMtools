#!/bin/bash
for file in *.log; do
  [ -f "$file" ] || continue
  awk '/Frequencies|虚频/{for(i=1;i<=NF;i++)if($i~/^-[0-9]/)print FILENAME,$i}' "$file"
done
