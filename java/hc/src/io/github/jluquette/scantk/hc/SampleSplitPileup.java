package io.github.jluquette.scantk.hc;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import htsjdk.samtools.SAMFileHeader;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

/**
 * A ReadPileup whose splitBySample() makes one pass over the reads.
 *
 * GATK 4.7.0.0's ReadPileup.splitBySample() filters the whole pileup once per
 * sample, looking up every read's sample each time: samples x reads lookups at
 * every locus that activity detection visits. This class looks up each read's
 * sample once and groups the elements, then builds exactly what GATK builds:
 *
 *  - the samples are those of getSamples(): each read's
 *    ReadUtils.getSampleName(read, header), collected into a HashSet in
 *    pileup order;
 *  - the result is a HashMap filled by walking that set in its iteration
 *    order, so the map iterates in the same order as GATK's;
 *  - each value is a new ReadPileup at the same location holding that
 *    sample's elements in pileup order (as makeFilteredPileup builds it);
 *  - reads without a sample go under unknownSampleName, or, if that is null,
 *    raise UserException.ReadMissingReadGroup for the first such read.
 *
 * Every other method is ReadPileup's own, on the same elements.
 */
final class SampleSplitPileup extends ReadPileup {

    private final List<PileupElement> elements;

    SampleSplitPileup(final ReadPileup pileup) {
        this(pileup, copy(pileup));
    }

    private SampleSplitPileup(final ReadPileup pileup, final List<PileupElement> elements) {
        super(pileup.getLocation(), elements);
        this.elements = elements;
    }

    private static List<PileupElement> copy(final ReadPileup pileup) {
        final List<PileupElement> list = new ArrayList<>(pileup.size());
        for (final PileupElement e : pileup) {
            list.add(e);
        }
        return list;
    }

    @Override
    public Map<String, ReadPileup> splitBySample(final SAMFileHeader header, final String unknownSampleName) {
        final Set<String> samples = new HashSet<>();        // as getSamples(): Collectors.toSet() in pileup order
        final Map<String, List<PileupElement>> bySample = new HashMap<>();
        for (final PileupElement e : elements) {
            final String sample = ReadUtils.getSampleName(e.getRead(), header);
            samples.add(sample);
            bySample.computeIfAbsent(sample, s -> new ArrayList<>()).add(e);
        }
        final Map<String, ReadPileup> toReturn = new HashMap<>();
        for (final String sample : samples) {
            final ReadPileup p = new ReadPileup(getLocation(), bySample.get(sample));
            if (sample != null) {
                toReturn.put(sample, p);
            } else if (unknownSampleName == null) {
                throw new UserException.ReadMissingReadGroup(p.iterator().next().getRead());
            } else {
                toReturn.put(unknownSampleName, p);
            }
        }
        return toReturn;
    }
}
