#!/usr/bin/env python
#
# Copyright (C) 2024-2025 biomodal Ltd. All rights reserved.
#


import pysam
import numpy as np
import argparse
import logging

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)

# define logger that includes timestamp

logger = logging.getLogger(__name__)


class MaskEndCHandler:
    """
    Handler that masks the end Cs of BAM reads.

    Attributes
    ----------
    num_bp_masked : int
        The number of bases from the end to consider for masking.
    """

    DEFAULT_NUM_BP_MASKED: int = 3

    def __init__(self, num_bp_masked=None, threads=1):
        self.num_bp_masked = num_bp_masked or self.DEFAULT_NUM_BP_MASKED
        if self.num_bp_masked <= 0:
            raise ValueError("num_bp_masked must be a positive integer")
        self.handler_stats = {"number_of_bases_masked": 0}
        self.threads = threads
        self.complement = {
            "A": "T",
            "T": "A",
            "G": "C",
            "C": "G",
            "N": "N",
            "a": "t",
            "t": "a",
            "g": "c",
            "c": "g",
            "n": "n",
        }

    def process_read(self, read):
        """
        Process a single BAM read and apply masking.

        Parameters
        ----------
        read : pysam.AlignedSegment
            The read to process.

        Returns
        -------
        bool
            True if the read was processed successfully.
        """
        is_rev = read.is_reverse
        if is_rev:
            seq = list(self._reverse_complement(read.query_sequence))
            qual = list(reversed(read.query_qualities))
        else:
            seq = list(read.query_sequence)
            qual = list(read.query_qualities)

        changed = False

        if read.is_unmapped or len(seq) < self.num_bp_masked:
            return read

        for idx in range(-self.num_bp_masked, 0):
            if seq[idx] == "C":
                seq[idx] = "N"
                qual[idx] = 2  # Optional: degrade quality score to 2
                self.handler_stats["number_of_bases_masked"] += 1
                changed = True

        if changed:
            read = self._trim_mm_tag(read, is_rev)
            if is_rev:
                read.query_sequence = self._reverse_complement("".join(seq))
                read.query_qualities = list(reversed(qual))
            else:
                read.query_sequence = "".join(seq)
                read.query_qualities = qual

        return read

    def _reverse_complement(self, sequence):

        # Generate the reverse complement
        return "".join(self.complement.get(base, base) for base in reversed(sequence))

    def _mm_tag_to_dict(self, mm_tag):
        """
        Parse the MM tag into a dictionary.

        Parameters
        ----------
        mm_tag : str
            The MM tag string (e.g., "C+m.,0,4,5;C+h.;C+C?;").

        Returns
        -------
        dict
            A dictionary where keys are base+modification types (e.g., "C+m") and
            values are lists of modification positions.
        """
        parsed_mm = {}
        modifications = mm_tag.split(";")

        for modification in modifications:
            if not modification:
                continue  # Skip empty entries
            if "+" not in modification:
                continue  # Invalid format, skip

            # Split into base+modification_type and positions
            base_mod, *positions = modification.split(",")

            parsed_mm[base_mod] = positions

        return parsed_mm

    def _trim_mm_tag(self, read, is_rev):
        changed = False
        new_mm_tag = ""
        mod_bases = read.modified_bases_forward
        if len(mod_bases) == 0:
            # no modifications (of any type), return
            return read

        # at what read cycle position should do we softmask
        thresh = read.query_length - self.num_bp_masked

        mm_dict = self._mm_tag_to_dict(read.get_tag("MM"))
        for tag, mm_tag_pos in mm_dict.items():
            if len(mm_tag_pos) == 0:
                # no positions with this modification, continue
                continue

            if is_rev:
                mm_tag_pos = mm_tag_pos[::-1]

            # extract read cycle positions of the modifications and make 1-based
            mod_positions = [pos + 1 for pos, _ in mod_bases.get((tag[0], 0, tag[2]))]
            # create boolean array of positions that should be softmasked
            is_softmasked = [pos >= thresh for pos in mod_positions]

            if np.sum(is_softmasked) == 0:
                # no softmasked positions, continue
                continue

            # remove softmasked positions from mm_tag
            softmasked_removed_mod_pos = [
                item for item, masked in zip(mm_tag_pos, is_softmasked) if not masked
            ]

            if is_rev:
                mm_dict[tag] = softmasked_removed_mod_pos[::-1]
            else:
                mm_dict[tag] = softmasked_removed_mod_pos

            changed = True

        if changed:
            for tag, positions in mm_dict.items():
                if len(positions) == 0:
                    new_mm_tag += f"{tag};"
                else:
                    new_mm_tag += f"{tag},{','.join(map(str, positions))};"

        read.set_tag("MM", new_mm_tag)

        return read

    def process_bam(self, input_bam, output_bam):
        """
        Process a BAM file and apply masking to all reads.

        Parameters
        ----------
        input_bam : str
            Path to the input BAM file.
        output_bam : str
            Path to the output BAM file.
        """
        bam_in = pysam.AlignmentFile(input_bam, "rb", threads=self.threads)
        bam_out = pysam.AlignmentFile(
            output_bam, "wb", header=bam_in.header, threads=self.threads
        )

        for read in bam_in:
            read = self.process_read(read)
            bam_out.write(read)

        bam_in.close()
        bam_out.close()
        logger.info(f"Finished processing BAM file: {input_bam}")
        logger.info(
            f"Number of bases masked: {self.handler_stats['number_of_bases_masked']}"
        )


def main():
    parser = argparse.ArgumentParser(
        description="Soft-mask cytosines (C) in the last N bases of BAM reads with Ns."
    )
    parser.add_argument(
        "-i", "--input_bam", required=True, help="Path to the input BAM file."
    )
    parser.add_argument(
        "-o", "--output_bam", required=True, help="Path to the output BAM file."
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=1,
        help="Number of threads to use.",
    )
    parser.add_argument(
        "-n",
        "--num_bp_masked",
        type=int,
        default=3,
        help="Number of bases from the end to mask (default: 3).",
    )

    args = parser.parse_args()

    logger.info(
        f"Softmasking C in last {args.num_bp_masked}bp of reads in {args.input_bam}"
    )

    masker = MaskEndCHandler(num_bp_masked=args.num_bp_masked, threads=args.threads)
    masker.process_bam(args.input_bam, args.output_bam)

    logger.info(f"Indexing output BAM file: {args.output_bam}")
    pysam.index(args.output_bam)

    logger.info("Finished softmasking C in BAM file.")


if __name__ == "__main__":
    main()
