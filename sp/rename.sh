#!/bin/bash
shopt -s nullglob

files=(bathy*.txt)
for ((idx = ${#files[@]} - 1; idx >= 0; idx--)); do
	i="${files[idx]}"
	numStr="${i//[^0-9]/}"
	num=$((10#${numStr} * 2))
	new=$(printf "bathy%04d.txt" "${num}")
	echo "Renaming ${i} to ${new}"
	mv -- "${i}" "${new}"
done
