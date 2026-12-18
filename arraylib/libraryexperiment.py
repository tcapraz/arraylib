#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from arraylib.config import get_input_files, get_pool_dicts, set_up_tmpdir
from arraylib.io import txt_writer
from arraylib.alignment import run_bowtie2, parse_bowtie2_output
from arraylib.generate_count_matrix import  get_count_matrix, get_hash_ids, filter_barcodes, local_filter_counts, global_filter_counts, remove_empty_rows
from arraylib.deconvolution import get_ambiguity, get_unambiguous_locations, coords2genes, transpose_location_summary, transpose_barcode_summary
from arraylib.predict_locations import predict_ambiguous_locations
import fast2q
from tnseeker.reads_trimmer import trim_reads
import os
import pandas as pd
import numpy as np

class LibraryExperiment(object): 
        """
        LibraryExperiment class used to perform individual analysis steps and
        store intermediate results.
        
        Parameters
        ----------
        cores : int
            number of cores to use
        map_quality : int
            minimum bowtie2 alignment quality score for each base to include read
        seq_quality : int
            minimum phred score for each base to include read
        gb_ref : str
            path to genbank reference file
        bowtie_ref : str
            path to bowtie reference file
        tn_seq : str
            transposon sequence (e.g. ATTGCCTA)
        tn_mismatches : int
            number of transposon mismatches allowed
        input_dir : str
            path to directory holding the input fastq files
        exp_design : str
            path to file indicating experimental design. The experimental design file 
            should have columns, Filename, Poolname and Pooldimension
        use_barcodes : bool
            whether to perform deconvolution only on barcodes without genomic alignment
        bar_upstream : str
            upstream sequence of barcode
        bar_downstream : str
            downstream sequence of barcode
        filter_thr : float
            threshold for local filter. read counts of a given mutant whose 
            percentage of the max read count is lower than filter_thr are set 
            to 0
        global_filter_thr : int
            threshold for global filter. read counts lower than 
            global_filter_thr are set to 0
        input_dir_2 : str, optional
            path to directory holding the mates of paired-end reads: for each
            input fastq file, a file of the same name. Single-end reads if None



        """
        def __init__(self, 
                     cores, 
                     map_quality, 
                     seq_quality, 
                     gb_ref, 
                     bowtie_ref, 
                     tn_seq,
                     tn_mismatches,
                     input_dir, 
                     exp_design,
                     use_barcodes, 
                     bar_upstream,
                     bar_downstream,
                     filter_thr,
                     global_filter_thr,
                     min_counts,
                     input_dir_2=None):
        
            # store input parameters
            self.cores = cores
            self.map_quality = map_quality
            self.seq_quality = seq_quality
            self.gb_ref = gb_ref
            self.bowtie_ref = bowtie_ref
            self.tn_seq = tn_seq
            self.tn_mismatches = tn_mismatches
            self.input_dir = input_dir
            self.exp_design = exp_design
            self.use_barcodes = use_barcodes
            self.filter_thr = filter_thr
            self.global_filter_thr = global_filter_thr
            self.min_counts = min_counts
            self.input_dir_2 = input_dir_2
            self.paired_end = input_dir_2 is not None
            if use_barcodes:
                self.bar_upstream = bar_upstream
                self.bar_downstream = bar_downstream
            
            # hardcode paths for intermediate results
            self.bowtie_res = os.path.join("temp", "alignment_result.csv")
            self.alignment = os.path.join("temp", "alignment.sam")
            
            
            self.file2pool, self.pool_dims = get_pool_dicts(self.exp_design)
            self.pools = np.sort(np.unique([i for j in list(self.pool_dims.values()) for i in j])).tolist()
        



        def get_genomic_seq(self, barcode_only=False):
            
            """ 
            Trims all the reads based on the presence of the transposon recognizing
            sequence. Only keeps the downstream genomic sequences after the 
            transposon border site.
            
            As side effect a temp folder is created in the current directory
            trimmed genomic sequences are written to temp/trimmed_sequences.fastq
            
            Parameters
            ----------
            barcode_only : bool
                whether to perform deconvolution only on barcodes without 
                genomic alignment
            """
            
            self.input_file_paths, self.input_file_names = get_input_files(self)
    
            set_up_tmpdir()
            
            # if barcode only mode is run no need to trim sequences for alignment
            if barcode_only:
                result = fast2q.count(self.input_file_paths, mode="extract",
                                      upstream=self.bar_upstream, downstream=self.bar_downstream,
                                      upstream_mismatches=1, downstream_mismatches=1, min_quality=0,
                                      upstream_min_quality=0, downstream_min_quality=0, cpus=self.cores)
        
                # one line per read (file name, pool, barcode) for write_count_matrix;
                # fast2q names each sample after its file, without the extensions
                with open(os.path.join("temp", "alignment_result.csv"), "w") as out:
                    for sample, counts in result.counts_df.items():
                        poolname = self.file2pool[sample.split(".")[0]]
                        for barcode, count in counts[counts > 0].items():
                            out.write(f"{sample},{poolname},0,nan,{barcode},nan\n" * int(count))
    
            else:
                # the pool travels in the read name, see parse_bowtie2_output
                reads_2, output_2 = None, None
                if self.paired_end:
                    reads_2 = [os.path.join(self.input_dir_2, os.path.basename(path)) for path in self.input_file_paths]
                    output_2 = os.path.join("temp", "trimmed_sequences_2.fastq")
                trim_reads(self.input_file_paths, os.path.join("temp", "trimmed_sequences.fastq"),
                           self.tn_seq, transposon_mismatches=self.tn_mismatches, min_phred=self.seq_quality,
                           barcode_up=self.bar_upstream if self.use_barcodes else None,
                           barcode_down=self.bar_downstream if self.use_barcodes else None,
                           barcode_up_mismatches=1, barcode_down_mismatches=1,
                           reads_2=reads_2, output_2=output_2,
                           name_suffixes=[f":POOL:{self.file2pool[name]}" for name in self.input_file_names],
                           threads=self.cores)
    
        
        def align_genomic_seq(self):
            """
            Aligns trimmed reads to reference using bowtie2. The output of bowtie2 
            is parsed and stored in temp/alignment_result.csv.
            """
            set_up_tmpdir()
    
            # clean previous alignments
            align_res = os.path.join("temp", "alignment_result.csv")
            if os.path.exists(align_res):
                os.remove(align_res)
                
            run_bowtie2(self)
            parse_bowtie2_output(self)
        
        def write_count_matrix(self, barcode_only=False):
            """
            Assembles count matrix from bowtie2 alignment. Performs counts per 
            million normalization and filters out spurious 
            barcodes with very little read counts for a given mutant.
            Stores 4 differently processed count matrices in LibraryExperiment:
                raw_count_matrix : contains raw counts for all detected mutants
                                with at least min_counts reads in total
                count_matrix : contains raw counts for detected mutants. Unless
                                barcode_only, barcodes that carry less than
                                10 % of the reads of their mutant (same
                                position and orientation) are removed, so
                                not every mutant passing min_counts is kept.
                                Written to count_matrix.csv
                normalized_count_matrix : cpm normalized count_matrix
                filtered_count_matrix : global filter applied to
                                        normalized_count_matrix, mutants
                                        that are then 0 in all pools removed,
                                        and local filter applied. This is
                                        the matrix used for deconvolution,
                                        written to filtered_count_matrix.csv
            Prints the number of barcodes remaining after each filter.
            
            Parameters
            ----------
            barcode_only : bool
                whether to perform deconvolution only on barcodes without 
                genomic alignment
            """
            bowtie_res = pd.read_csv(self.bowtie_res, 
                                   names=["id_in_pool","pool","coord","orientation","barcode", "ref"],
                                   dtype= {"id_in_pool": str, "pool": str, "coord":str, "orientation":str, "barcode":str, "ref":str})
                
            bowtie_res["barcode"] = bowtie_res["barcode"].astype(str)
        
            # barcodes that were not found are treated the same (can't distinguish between them)
            # concat orientation, coordinate and barcode to create unique ids
            bowtie_res["unique_id"] = bowtie_res["orientation"].astype(str) +";" +\
                bowtie_res["coord"].astype(str)+ ";"   + bowtie_res["barcode"].astype(str)+ ";"  + bowtie_res["ref"].astype(str)
            
            encoded_ids = get_hash_ids(bowtie_res["unique_id"])
            
            assert len(np.unique(encoded_ids)) == len(np.unique(bowtie_res["unique_id"])), "Hashed ids not unique!"
    
            count_mat = get_count_matrix(encoded_ids, bowtie_res, self)
            self.raw_count_mat = count_mat

            def report(step, mat):
                print(f"  {step:<40}{len(mat):>8} barcodes")

            print("Barcodes remaining after each filter:")
            print(f"  {'detected':<40}{len(np.unique(encoded_ids)):>8} barcodes")
            report(f"min counts (>= {self.min_counts} reads)", count_mat)

            if not barcode_only:
                count_mat = filter_barcodes(count_mat, self)
                report("barcode filter (>= 10% of mutant reads)", count_mat)
            self.count_mat = count_mat
            count_mat.to_csv("count_matrix.csv", index=False, float_format="%.0f")

            # normalize count matrix to counts per million
            normalized_count_mat = self.count_mat.copy()
            counts = normalized_count_mat[self.pools].values.astype(float)
            normalized_count_mat[self.pools] = (counts/np.sum(counts, axis=0))*1e6
            self.normalized_count_mat = normalized_count_mat

            # filters on CPM values to reduce noise
            filtered_count_mat = normalized_count_mat.copy()
            filtered_count_mat[self.pools] = global_filter_counts(
                filtered_count_mat[self.pools].values.astype(float), thr=self.global_filter_thr)
            filtered_count_mat = remove_empty_rows(filtered_count_mat, self.pools)
            report(f"global filter (>= {self.global_filter_thr} CPM)", filtered_count_mat)
            filtered_count_mat[self.pools] = local_filter_counts(
                filtered_count_mat[self.pools].values.astype(float), thr=self.filter_thr)
            # the local filter never removes a barcode (its max always passes)
            report(f"local filter (>= {self.filter_thr} x barcode max)", filtered_count_mat)
            self.filtered_count_mat = filtered_count_mat
            filtered_count_mat.to_csv("filtered_count_matrix.csv", index=False)
            
        def deconvolve(self, barcode_only=False, count_mat="filtered"):
            """
            Deconvolve mutant count matrix and return summary output with 
            genes names.
            
            Parameters
            ----------
            barcode_only : bool
                whether to perform deconvolution only on barcodes without 
                genomic alignment
            count_mat : str
                which count matrix to use options are (raw, bc_filtered, normalized, filtered)
            
            """
    
            unambiguous_data, ambiguous_data= get_ambiguity(self, count_mat)
            unambiguous_locations =  get_unambiguous_locations(unambiguous_data, self)
            ambiguous_locations = predict_ambiguous_locations(ambiguous_data, self)
            locations = pd.concat([unambiguous_locations, ambiguous_locations])
            temppath = os.path.join("temp", "locations.csv")
            locations.to_csv(temppath)
           
            if barcode_only:
                locations.drop(["Reference", "Feature", "Orientation"], axis=1, inplace=True)
                locations.to_csv("barcode_location_summary.csv", index=False)
                self.location_summary = locations

                transposed_barcode_summary = transpose_barcode_summary(self, locations)
                self.transposed_barcode_summary = transposed_barcode_summary
                transposed_barcode_summary.to_csv("well_barcode_summary.csv", index=False)
    
            else:
                location_summary = coords2genes(self, locations)
                self.location_summary = location_summary
                location_summary.to_csv("mutant_location_summary.csv", index=False)
                
                transposed_location_summary = transpose_location_summary(self, location_summary)
                self.transposed_location_summary = transposed_location_summary
                transposed_location_summary.to_csv("well_location_summary.csv", index=False)
            
        # def deconvolve_validation(self, barcode_only=False):
        #     """
        #     Deconvolve mutant count matrix and return summary output with 
        #     genes names.
            
        #     Parameters
        #     ----------
        #     barcode_only : bool
        #         whether to perform deconvolution only on barcodes without 
        #         genomic alignment
        #     """
        #     # normalize to library size and filter low reads
    
            
        
        #     unambiguous_data, ambiguous_data= get_ambiguity(self)
        #     unambiguous_locations =  get_unambiguous_locations(unambiguous_data, self)
        #     ambiguous_locations = predict_ambiguous_locations(ambiguous_data, self)
        #     locations = pd.concat([unambiguous_locations, ambiguous_locations])
        #     temppath = os.path.join("temp", "locations.csv")
        #     locations.to_csv(temppath)
      

# experiment = LibraryExperiment(8,30,10,"gb_ref/UTI89.gb", "bowtie_ref/UTI89", 
#                                 "AGATGTGTATAAGAGACAG", 1, "input", "barcodes.csv",
#                                 True, "CGAGGTCTCT", "CGTACGCTGC")
# experiment.get_genomic_seq()        
# experiment.align_genomic_seq()        
# experiment.write_count_matrix()
# experiment.deconvolve()
