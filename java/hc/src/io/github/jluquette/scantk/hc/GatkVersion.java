package io.github.jluquette.scantk.hc;

import org.broadinstitute.hellbender.Main;

/**
 * The exact GATK version scantk's Java tools are built and tested against.
 *
 * scantk hc reuses GATK's HaplotypeCaller engine and must reproduce its output
 * exactly, so any other GATK version is refused. Developers can bypass the
 * check with SCANTK_ALLOW_ANY_GATK=1; results are then untested.
 */
public final class GatkVersion {

    public static final String REQUIRED = "4.7.0.0";

    private GatkVersion() { }

    /** The version recorded in the GATK jar's manifest, or null if absent. */
    public static String found() {
        final Package p = Main.class.getPackage();
        return p == null ? null : p.getImplementationVersion();
    }

    public static void requireExact() {
        final String v = found();
        if (REQUIRED.equals(v)) {
            return;
        }
        if ("1".equals(System.getenv("SCANTK_ALLOW_ANY_GATK"))) {
            System.err.println("scantk: WARNING: GATK " + v + " found, " + REQUIRED
                    + " required; continuing because SCANTK_ALLOW_ANY_GATK=1 (results untested)");
            return;
        }
        System.err.println("scantk: GATK " + REQUIRED + " is required, but the GATK jar on the classpath is "
                + (v == null ? "of unknown version" : v) + ".");
        System.err.println("scantk: install gatk4 ==" + REQUIRED + " or set SCANTK_GATK_JAR to its local jar.");
        System.exit(2);
    }
}
