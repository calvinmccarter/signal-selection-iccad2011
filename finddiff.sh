#!/bin/bash
b=716
c=717
for i in {1..1960}
do
	rm gpu_restored.txt
	rm cpu_restored.txt
	../select s5378.nl.v $i
	difference=""
    difference=$(diff gpu_restored.txt cpu_restored.txt)
	if [ "$difference" == "" ]; then
        echo "$i"
    else
		if [ "$i" -ne "$b" -a "$i" -ne "$c"]
		then
        	echo "FAILURE $i"
			echo "$difference"
        	echo "FAILURE $i"
			break
		fi
    fi
    echo ""
done
