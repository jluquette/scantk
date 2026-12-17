package io.github.jluquette.scantk.hc;

import java.util.Collections;
import java.util.List;

import org.broadinstitute.hellbender.Main;

/**
 * Entry point for scantk's Java tools.
 *
 * Runs on GATK's command-line framework, so argument parsing, logging and
 * exit codes behave as in GATK. Only scantk's own tools are offered: GATK's
 * tools stay reachable through GATK itself.
 *
 * GATK is an external dependency pinned to one exact version
 * ({@link GatkVersion#REQUIRED}); the check runs before any tool starts.
 */
public final class ScantkMain extends Main {

    @Override
    protected List<String> getPackageList() {
        return Collections.singletonList("io.github.jluquette.scantk");
    }

    @Override
    protected String getCommandLineName() {
        return "scantk";
    }

    @Override
    protected void printVersionInfo(final java.io.PrintStream out) {
        out.println("scantk (development)");
        out.println("GATK version: " + GatkVersion.found() + " (required: " + GatkVersion.REQUIRED + ")");
    }

    public static void main(final String[] args) {
        GatkVersion.requireExact();
        new ScantkMain().mainEntry(args);
    }
}
