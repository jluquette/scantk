package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import htsjdk.samtools.CigarElement;
import htsjdk.samtools.CigarOperator;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;

import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

/**
 * scantk: I reads, the reads a cell's own HaplotypeCaller run ties to an indel.
 *
 * Around each engine call scantk turns recording on ({@link #begin}); the genotyping
 * engine hands over the region's read likelihoods once the haplotypes' events are
 * known ({@link #record}), and scantk takes the result ({@link #finish}). A read is
 * recorded when its most likely haplotype (GATK's tie-breaking) carries an indel
 * event that the read overlaps. Flags per read (bit field, also the XI tag):
 *
 *  - {@link #HAP_INDEL}: best haplotype has an indel the read overlaps;
 *  - {@link #INFORMATIVE}: and the read is informative for that haplotype
 *    (GATK's BestAllele.isInformative: best beats second best by its threshold);
 *  - {@link #CIGAR_INDEL}: set by scantk from the read's own alignment (I or D);
 *  - {@link #COMPANION}: best haplotype has an indel the read does NOT overlap, and the
 *    read is informative for that haplotype: it carries the haplotype's other defining
 *    features (e.g. a nearby SNV), so a joint assembly can rebuild the indel haplotype.
 *
 * The indel events behind HAP_INDEL are kept too ({@link #events}; the XE tag), as
 * POS:REF:ALT joined by ';', so evidence can be matched to an allele.
 *
 * The state lives on the engine's ScantkEngineContext. Nothing is recorded unless begin()
 * was called on that context, so HaplotypeCaller's output is unchanged.
 */
public final class ScantkIReads {

    public static final int HAP_INDEL = 1;
    public static final int INFORMATIVE = 2;
    public static final int CIGAR_INDEL = 4;
    public static final int COMPANION = 8;

    private ScantkIReads() { }

    /** A read's identity within one contig pass: name, mate and supplementary flags. */
    public static String key(final GATKRead r) {
        final int which = (r.isPaired() && r.isSecondOfPair() ? 2 : 1) + (r.isSupplementaryAlignment() ? 4 : 0);
        return r.getName() + "/" + which;
    }

    public static boolean cigarHasIndel(final GATKRead r) {
        for (final CigarElement e : r.getCigarElements()) {
            if (e.getOperator() == CigarOperator.I || e.getOperator() == CigarOperator.D) {
                return true;
            }
        }
        return false;
    }

    public static void begin(final ScantkEngineContext c) {
        c.iReadFlags = new HashMap<>();
        c.iReadEvents = new HashMap<>();
    }

    /** The events recorded since begin() (call before finish()). */
    public static Map<String, java.util.TreeSet<String>> events(final ScantkEngineContext c) {
        final Map<String, java.util.TreeSet<String>> e = c.iReadEvents;
        return e == null ? Collections.emptyMap() : e;
    }

    public static Map<String, Integer> finish(final ScantkEngineContext c) {
        final Map<String, Integer> m = c.iReadFlags;
        c.iReadFlags = null;
        c.iReadEvents = null;
        return m == null ? Collections.emptyMap() : m;
    }

    /** Called by the genotyping engine after EventMap.buildEventMapsForHaplotypes. */
    static void record(final ScantkEngineContext c, final AlleleLikelihoods<GATKRead, Haplotype> likelihoods) {
        final Map<String, Integer> m = c == null ? null : c.iReadFlags;
        if (m == null) {
            return;
        }
        final Map<Haplotype, List<Event>> indels = new IdentityHashMap<>();
        for (int s = 0; s < likelihoods.numberOfSamples(); s++) {
            for (final AlleleLikelihoods<GATKRead, Haplotype>.BestAllele best
                    : likelihoods.bestAllelesBreakingTies(likelihoods.getSample(s))) {
                final Haplotype h = best.allele;
                if (h == null || h.isReference()) {
                    continue;
                }
                final List<Event> events = indels.computeIfAbsent(h, ScantkIReads::indelEvents);
                if (events.isEmpty()) {
                    continue;
                }
                final GATKRead r = best.evidence;
                java.util.TreeSet<String> hit = null;
                for (final Event e : events) {
                    if (r.getStart() <= e.getEnd() && r.getEnd() >= e.getStart()) {
                        if (hit == null) {
                            hit = c.iReadEvents.computeIfAbsent(key(r), k -> new java.util.TreeSet<>());
                        }
                        hit.add(e.getStart() + ":" + e.refAllele().getBaseString() + ":" + e.altAllele().getBaseString());
                    }
                }
                if (hit != null) {
                    m.merge(key(r), HAP_INDEL | (best.isInformative() ? INFORMATIVE : 0), (a, b) -> a | b);
                } else if (best.isInformative()) {
                    m.merge(key(r), COMPANION, (a, b) -> a | b);
                }
            }
        }
    }

    private static List<Event> indelEvents(final Haplotype h) {
        final List<Event> out = new ArrayList<>();
        if (h.getEventMap() != null) {
            for (final Event e : h.getEventMap().getEvents()) {
                if (e.isIndel() || e.refAllele().length() != e.altAllele().length()) {
                    out.add(e);
                }
            }
        }
        return out;
    }
}
