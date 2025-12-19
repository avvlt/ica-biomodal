#!/bin/bash
#
#Copyright (C) 2023-2025 biomodal Ltd. All rights reserved.
#

#Function to take a genome in bed file format
# (one line per chromosome) and a list of primary
# assemblies in order to parallelise primary 
# assemblies and non-primary contigs separately.
# Output is written to stdout.

function prepare_parallelisation {

  function_name="prepare_parallelisation"
    
    #Enable flag usage when running function
    while test $# -gt 0; do

      case "$1" in
        -h|--help)
          echo "Function to prepare parallelisation of primary assemblies and additional contigs"
          echo " "
          echo "options:"
          echo "-h, --help                show brief help"
          echo "-r, --ref_genome_bed,     Reference genome in bed file format (one line per chromosome)"
          echo "-p, --primary_assemblies  Primary assembly list (space delimited) e.g., chr1 chr2 chr3 ... chrY "
          exit 0
          ;;
        -r|--ref_genome_bed)
          shift
          if test $# -gt 0; then
            genome_bed=$1
          else
            echo "No genome in bed format was specified to function $prepare_parallelisation, run --help for usage"
            exit 1
          fi
          shift
          ;;
        -p|--primary_assemblies)
          shift
          if test $# -gt 0; then
              primary_assembly_list=($1)
          else
              echo "No primary assemblies was specified to function $prepare_parallelisation, run --help for usage"
              exit 1
          fi
          shift
          ;;
        *)
          echo "Invalid input arguments specified, run --help for usage"
          exit 1
          ;;
      esac
    done

    #Prepare contigs in text format used for parallelisation.
    # Separates primary assemblies into one parallelisation 
    # while additional contigs are grouped together in separate
    # parallelisation. 
    cat $genome_bed | while read line 
     do 
        contig_spec=( $line ) 
        primary_assembly=false 
        start=$(expr ${contig_spec[1]} + 1) 
        interval=$(echo ${contig_spec[0]}:${start}-${contig_spec[2]}) 

        #Loop through primary assemblies    
        for i in "${primary_assembly_list[@]}"
            do 
            if [[ "$i" == "${contig_spec[0]}" ]];
            then 
                primary_assembly=true 
            fi 
            done
    
            #Logic to determine if primary assembly or not
            if [[ $primary_assembly == "true" ]];
            then 
                echo $interval >> chroms_bashout.txt 
            else 
                echo $interval >> contigs.intervals 
            fi 
    done

 #Primary assemblies specified as one group while additional
 # contigs are parallelised separately.
 echo contigs.intervals >> chroms_bashout.txt 
 cat chroms_bashout.txt

}

