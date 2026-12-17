package io.github.jluquette.scantk.hc;

import static io.github.jluquette.scantk.hc.TestMain.check;

import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.Map;
import java.util.Random;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.pileup.ReadPileup;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;

/**
 * SampleSplitPileup.splitBySample must return exactly what GATK's
 * ReadPileup.splitBySample returns: the same keys in the same iteration
 * order, the same PileupElement objects in the same order per sample, the
 * same location, and the same exception for reads without a sample.
 */
final class SampleSplitPileupTest {

    // "Aa" and "BB" (and their concatenations) share String.hashCode(), so
    // they land in the same HashMap bucket, where insertion order shows.
    private static final String[] NAMES = {
            "Aa", "BB", "AaAa", "BBBB", "AaBB", "BBAa", "Bulk_NA12878", "PTA_NA12878_C1",
            "SCMDA_NA12878_C1", "s1", "s2", "s3", "neuron", "heart", "liver", "x"};

    static void run() {
        final Random rng = new Random(20261217L);
        for (int trial = 0; trial < 3000; trial++) {
            final int nSamples = 1 + rng.nextInt(12);
            final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1_000_000);
            final List<String> rgIds = new ArrayList<>();
            for (int s = 0; s < nSamples; s++) {
                final int rgsForSample = 1 + rng.nextInt(3);
                for (int g = 0; g < rgsForSample; g++) {
                    final String id = "rg" + s + "_" + g;
                    final SAMReadGroupRecord rg = new SAMReadGroupRecord(id);
                    rg.setSample(NAMES[(s * 7 + trial) % NAMES.length] + (s >= NAMES.length ? "_" + s : ""));
                    header.addReadGroup(rg);
                    rgIds.add(id);
                }
            }
            // Read groups with no SM, and ids missing from the header, give a null sample.
            final boolean allowMissing = trial % 3 == 0;
            if (allowMissing) {
                header.addReadGroup(new SAMReadGroupRecord("noSM"));
            }

            final int depth = rng.nextInt(60);
            final List<PileupElement> elements = new ArrayList<>();
            for (int r = 0; r < depth; r++) {
                final GATKRead read = ArtificialReadUtils.createArtificialRead(header, "r" + r, 0, 100, 50);
                if (allowMissing && rng.nextInt(10) == 0) {
                    switch (rng.nextInt(3)) {
                        case 0 -> read.setReadGroup(null);
                        case 1 -> read.setReadGroup("noSM");
                        default -> read.setReadGroup("notInHeader");
                    }
                } else {
                    read.setReadGroup(rgIds.get(rng.nextInt(rgIds.size())));
                }
                elements.add(PileupElement.createPileupForReadAndOffset(read, rng.nextInt(50)));
            }
            final SimpleInterval loc = new SimpleInterval("1", 120, 120);
            final ReadPileup gatk = new ReadPileup(loc, new ArrayList<>(elements));
            final ReadPileup ours = new SampleSplitPileup(new ReadPileup(loc, new ArrayList<>(elements)));

            for (final String unknown : new String[]{null, "UNKNOWN"}) {
                compare(trial, header, unknown, gatk, ours);
            }
        }
    }

    private static void compare(final int trial, final SAMFileHeader header, final String unknown,
                                final ReadPileup gatk, final ReadPileup ours) {
        Map<String, ReadPileup> expected = null;
        Map<String, ReadPileup> actual = null;
        Throwable expectedError = null;
        Throwable actualError = null;
        try {
            expected = gatk.splitBySample(header, unknown);
        } catch (final RuntimeException e) {
            expectedError = e;
        }
        try {
            actual = ours.splitBySample(header, unknown);
        } catch (final RuntimeException e) {
            actualError = e;
        }
        final String where = "trial " + trial + ", unknownSampleName " + unknown + ": ";
        if (expectedError != null || actualError != null) {
            check(expectedError != null && actualError != null
                            && expectedError.getClass() == actualError.getClass()
                            && String.valueOf(expectedError.getMessage()).equals(String.valueOf(actualError.getMessage())),
                    where + "exceptions differ: GATK " + expectedError + ", scantk " + actualError);
            return;
        }
        check(new ArrayList<>(expected.keySet()).equals(new ArrayList<>(actual.keySet())),
                where + "sample order differs: GATK " + expected.keySet() + ", scantk " + actual.keySet());
        for (final String sample : expected.keySet()) {
            final ReadPileup e = expected.get(sample);
            final ReadPileup a = actual.get(sample);
            check(e.getLocation().equals(a.getLocation()), where + "location differs for " + sample);
            check(e.size() == a.size(), where + "size differs for " + sample);
            final Iterator<PileupElement> ei = e.iterator();
            final Iterator<PileupElement> ai = a.iterator();
            while (ei.hasNext()) {
                check(ei.next() == ai.next(), where + "elements differ for " + sample);
            }
        }
    }
}
