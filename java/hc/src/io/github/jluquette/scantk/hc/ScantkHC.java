package io.github.jluquette.scantk.hc;

import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCaller;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;

/**
 * scantk hc: SCAN2's replacement for GATK HaplotypeCaller.
 *
 * Stage S0/S2 baseline: GATK's HaplotypeCaller, unchanged, behind scantk's own
 * entry point. Later stages change how reads are traversed (one pass for both
 * mapping-quality thresholds, per-sample pileups) while keeping output
 * identical to GATK HaplotypeCaller with SCAN2's arguments.
 */
@CommandLineProgramProperties(
        summary = "SCAN2 variant discovery: GATK HaplotypeCaller with SCAN2's traversal (output identical to GATK HaplotypeCaller)",
        oneLineSummary = "SCAN2 variant discovery (HaplotypeCaller-compatible)",
        programGroup = ShortVariantDiscoveryProgramGroup.class
)
public final class ScantkHC extends HaplotypeCaller {
}
