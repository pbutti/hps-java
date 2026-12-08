package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;
import static org.junit.Assume.assumeTrue;

import java.util.List;

import org.hps.conditions.database.DatabaseConditionsManager;
import org.hps.conditions.svt.SvtAlignmentConstant;
import org.hps.conditions.svt.SvtAlignmentConstant.SvtAlignmentConstantCollection;
import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.jdom.Document;
import org.junit.Test;

/**
 * Integration test (needs the conditions database and network; opt-in):
 * with {@code -Dorg.hps.conditions.enableSvtAlignmentConstants} the tracker
 * alignment comes from the {@code svt_alignments} table. The exported geometry
 * must equal the nominal compact geometry (all constants 0) with exactly the
 * database constants applied. That is the "nominal geometry first, alignment
 * from the database later" workflow planned for the C++ side.
 *
 * <pre>
 * mvn test -pl tracking -Dtest=SvtGeometryDatabaseAlignmentIT -Dhps.acts.dbTests=true \
 *     -Dorg.lcsim.cacheDir=/path/with/space [-Dhps.acts.dbDetector=... -Dhps.acts.dbRun=...]
 * </pre>
 * Defaults to HPS-EngRun2015-Nominal-v1 run 5037, which has svt_alignments in the
 * database. (The 2021 run 14272 has none; see {@link SvtGeometryMissingDbAlignmentIT}.)
 * Skipped (with a reason) if the chosen run has no svt_alignments conditions.
 */
public class SvtGeometryDatabaseAlignmentIT {

    @Test
    public void databaseAlignmentEqualsNominalPlusDatabaseConstants() throws Exception {
        assumeTrue("set -Dhps.acts.dbTests=true to run conditions-database tests", Boolean.getBoolean("hps.acts.dbTests"));
        String detector = System.getProperty("hps.acts.dbDetector", "HPS-EngRun2015-Nominal-v1");
        int run = Integer.getInteger("hps.acts.dbRun", 5037);

        DatabaseConditionsManager mgr = DatabaseConditionsManager.getInstance();
        System.setProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY, "true");
        try {
            try {
                mgr.setDetector(detector, run);
            } catch (RuntimeException e) {
                assumeTrue("no usable svt_alignments for " + detector + " run " + run + ": " + e, false);
            }
            assumeTrue("no svt_alignments conditions for run " + run, mgr.hasConditionsRecord("svt_alignments"));
            SvtAlignmentConstantCollection constants = mgr.getCachedConditions(SvtAlignmentConstantCollection.class,
                    "svt_alignments").getCachedData();
            assumeTrue("empty svt_alignments for run " + run, constants.size() > 0);
            List<SensorGeometry> fromDb = SvtGeometryExporter.extract(mgr.getDetectorObject());
            assertEquals("database", parse(toJson(mgr.getDetectorObject())).getString("alignment_source"));

            // offline: nominal compact + the same constants
            Document doc = SvtTestDetectors.setAllConstants(SvtTestDetectors.compact(detector), "0.0");
            int nonZero = 0;
            for (SvtAlignmentConstant c : constants) {
                SvtTestDetectors.setOrAddConstant(doc, c.getParameter(), Double.toString(c.getValue()));
                if (c.getValue() != 0.0) ++nonZero;
            }
            System.out.printf("svt_alignments for %s run %d: %d constants (%d non-zero), collection %d%n", detector,
                    run, constants.size(), nonZero, constants.getCollectionId());
            System.clearProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);  // offline build reads the compact
            List<SensorGeometry> offline = SvtGeometryExporter.extract(SvtTestDetectors.build(doc));
            assertSameGeometry("database alignment vs nominal + database constants", offline, fromDb, 1e-9, 1e-12);
            if (nonZero > 0) {
                List<SensorGeometry> nominal = SvtGeometryExporter.extract(SvtTestDetectors.build(
                        SvtTestDetectors.setAllConstants(SvtTestDetectors.compact(detector), "0.0")));
                double[] d = maxDifference(nominal, fromDb);
                assertTrue("non-zero database constants change the geometry", d[0] > 0 || d[1] > 0);
            }
        } finally {
            System.clearProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);
        }
    }
}
