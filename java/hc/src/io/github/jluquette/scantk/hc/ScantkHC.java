package io.github.jluquette.scantk.hc;

import java.util.Collection;
import java.util.List;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.ArgumentCollection;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.engine.AssemblyRegionEvaluator;
import org.broadinstitute.hellbender.engine.AssemblyRegionWalker;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.tools.walkers.annotator.Annotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.HaplotypeFilteringAnnotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ReferenceConfidenceMode;
import org.broadinstitute.hellbender.transformers.DRAGENMappingQualityReadTransformer;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;

/**
 * scantk hc: SCAN2's replacement for GATK HaplotypeCaller.
 *
 * A walker of its own that creates and drives GATK's HaplotypeCallerEngine,
 * wired exactly as GATK 4.7.0.0's HaplotypeCaller wires it: same read filters
 * and transformers, same annotations, same engine construction, same VCF
 * writer and header. Owning the engine is what lets later stages run more than
 * one engine from a single pass over the reads.
 *
 * Accepts HaplotypeCaller's arguments. DRAGEN and flow-based modes are
 * refused: SCAN2 uses neither, and the exactness tests do not cover them.
 */
@CommandLineProgramProperties(
        summary = "SCAN2 variant discovery: GATK HaplotypeCaller's engine driven by scantk (output identical to GATK HaplotypeCaller)",
        oneLineSummary = "SCAN2 variant discovery (HaplotypeCaller-compatible)",
        programGroup = ShortVariantDiscoveryProgramGroup.class
)
public final class ScantkHC extends AssemblyRegionWalker {

    @ArgumentCollection
    private HaplotypeCallerArgumentCollection hcArgs = new HaplotypeCallerArgumentCollection();

    @Argument(fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
              shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME,
              doc = "File to which variants should be written")
    public GATKPath outputVCF;

    private VariantContextWriter vcfWriter;
    private HaplotypeCallerEngine hcEngine;

    @Override
    public List<ReadFilter> getDefaultReadFilters() {
        return HaplotypeCallerEngine.makeStandardHCReadFilters();
    }

    @Override
    protected String[] customCommandLineValidation() {
        // HaplotypeCallerArgumentCollection's isDragenGATKMode() and
        // isFlowBasedCallingMode() are package-private; these are their bodies.
        final boolean dragen = hcArgs.dragen3412mode || hcArgs.dragen378Mode;
        final boolean flow = hcArgs.flowMode != HaplotypeCallerArgumentCollection.FlowMode.NONE;
        if (dragen || flow) {
            throw new UserException("scantk hc does not support DRAGEN or flow-based calling modes");
        }
        return null;
    }

    @Override
    public ReadTransformer makePreReadFilterTransformer() {
        return HaplotypeCallerEngine.makeStandardHCReadTransformer();
    }

    @Override
    public ReadTransformer makePostReadFilterTransformer() {
        return super.makePostReadFilterTransformer().andThen(
                hcArgs.transformDRAGENMapQ ? new DRAGENMappingQualityReadTransformer() : ReadTransformer.identity());
    }

    @Override
    public List<Class<? extends Annotation>> getDefaultVariantAnnotationGroups() {
        return HaplotypeCallerEngine.getStandardHaplotypeCallerAnnotationGroups();
    }

    @Override
    public boolean useVariantAnnotations() {
        return true;
    }

    private boolean referenceConfidenceMode() {
        return hcArgs.emitReferenceConfidence != ReferenceConfidenceMode.NONE;
    }

    @Override
    public Collection<Annotation> makeVariantAnnotations() {
        final Collection<Annotation> annotations = super.makeVariantAnnotations();
        if (hcArgs.filterAlleles) {
            annotations.add(new HaplotypeFilteringAnnotation());
        }
        return referenceConfidenceMode()
                ? HaplotypeCallerEngine.filterReferenceConfidenceAnnotations(annotations)
                : annotations;
    }

    @Override
    public AssemblyRegionEvaluator assemblyRegionEvaluator() {
        return hcEngine;
    }

    @Override
    public boolean shouldTrackPileupsForAssemblyRegions() {
        return hcArgs.pileupDetectionArgs.usePileupDetection;
    }

    @Override
    public void onTraversalStart() {
        if (referenceConfidenceMode() && hcArgs.maxMnpDistance > 0) {
            logger.warn("MNP support enabled in GVCF mode: generated GVCFs that contain MNPs can only be genotyped individually");
        }
        final VariantAnnotatorEngine annotatorEngine = new VariantAnnotatorEngine(
                makeVariantAnnotations(), hcArgs.dbsnp.dbsnp, hcArgs.comps, referenceConfidenceMode(), false);
        hcEngine = new HaplotypeCallerEngine(hcArgs, assemblyRegionArgs, createOutputBamIndex, createOutputBamMD5,
                getHeaderForReads(),
                new CachingIndexedFastaSequenceFile(referenceArguments.getReferenceSpecifier()),
                annotatorEngine);
        final SAMSequenceDictionary dict = getHeaderForReads().getSequenceDictionary();
        vcfWriter = hcEngine.makeVCFWriter(outputVCF, dict, createOutputVariantIndex, createOutputVariantMD5,
                outputSitesOnlyVCFs);
        hcEngine.writeHeader(vcfWriter, dict, getDefaultToolVCFHeaderLines());
    }

    @Override
    public void apply(final AssemblyRegion region, final ReferenceContext referenceContext,
                      final FeatureContext featureContext) {
        final List<VariantContext> calls = hcEngine.callRegion(region, featureContext, referenceContext);
        calls.forEach(vcfWriter::add);
    }

    @Override
    public void closeTool() {
        if (vcfWriter != null) {
            vcfWriter.close();
        }
        if (hcEngine != null) {
            hcEngine.shutdown();
        }
    }
}
