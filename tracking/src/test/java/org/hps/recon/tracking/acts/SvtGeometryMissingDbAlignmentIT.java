package org.hps.recon.tracking.acts;

import static org.junit.Assert.*;
import static org.junit.Assume.assumeTrue;

import org.hps.conditions.database.DatabaseConditionsManager;
import org.junit.Test;

/**
 * Integration test (needs the conditions database and network; opt-in):
 * if database alignment is requested for a run without svt_alignments, building
 * the detector must fail loudly instead of silently falling back to the nominal
 * geometry. Run 14272 (2021) has no svt_alignments.
 *
 * <pre>
 * mvn test -pl tracking -Dtest=SvtGeometryMissingDbAlignmentIT -Dhps.acts.dbTests=true -Dorg.lcsim.cacheDir=...
 * </pre>
 */
public class SvtGeometryMissingDbAlignmentIT {

    @Test
    public void missingDatabaseAlignmentFailsLoudly() throws Exception {
        assumeTrue("set -Dhps.acts.dbTests=true to run conditions-database tests", Boolean.getBoolean("hps.acts.dbTests"));
        String detector = System.getProperty("hps.acts.dbDetector", SvtTestDetectors.DETECTOR);
        int run = Integer.getInteger("hps.acts.dbRun", 14272);
        System.setProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY, "true");
        try {
            DatabaseConditionsManager mgr = DatabaseConditionsManager.getInstance();
            mgr.setDetector(detector, run);
            assumeTrue("run " + run + " unexpectedly has svt_alignments; pick a run without",
                    !mgr.hasConditionsRecord("svt_alignments"));
            try {
                mgr.getDetectorObject();
                fail("detector built without database alignment constants (silent nominal fallback?)");
            } catch (RuntimeException expected) {
                Throwable t = expected;
                boolean mentionsAlignment = false;
                while (t != null) {
                    mentionsAlignment |= String.valueOf(t.getMessage()).contains("alignment");
                    t = t.getCause();
                }
                assertTrue("error mentions the alignment: " + expected, mentionsAlignment);
            }
        } finally {
            System.clearProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);
        }
    }
}
