package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;
import static org.junit.Assume.assumeTrue;

import java.util.List;

import org.hps.conditions.database.DatabaseConditionsManager;
import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.junit.Test;

/**
 * Integration test (needs the conditions database and network; opt-in):
 * the detector set up by the conditions system, as in a reconstruction job,
 * must export the same SVT geometry as the offline build from the compact XML
 * used by the unit tests.
 *
 * <pre>
 * mvn test -pl tracking -Dtest=SvtGeometryConditionsIT -Dhps.acts.dbTests=true \
 *     -Dorg.lcsim.cacheDir=/path/with/space [-Dhps.acts.dbDetector=... -Dhps.acts.dbRun=...]
 * </pre>
 */
public class SvtGeometryConditionsIT {

    @Test
    public void conditionsSystemBuildsTheSameGeometryAsTheCompactReader() throws Exception {
        assumeTrue("set -Dhps.acts.dbTests=true to run conditions-database tests", Boolean.getBoolean("hps.acts.dbTests"));
        assertNull("alignment must come from the compact file in this test",
                System.getProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY));
        String detector = System.getProperty("hps.acts.dbDetector", SvtTestDetectors.DETECTOR);
        int run = Integer.getInteger("hps.acts.dbRun", 14272);

        DatabaseConditionsManager mgr = DatabaseConditionsManager.getInstance();
        mgr.setDetector(detector, run);
        List<SensorGeometry> viaConditions = SvtGeometryExporter.extract(mgr.getDetectorObject());
        List<SensorGeometry> offline = SvtGeometryExporter.extract(
                SvtTestDetectors.build(SvtTestDetectors.compact(detector)));
        assertEquals(40, viaConditions.size());
        assertSameGeometry(detector + " run " + run + ": conditions system vs compact reader", offline,
                viaConditions, 1e-12, 1e-12);
        assertEquals("compact", parse(toJson(mgr.getDetectorObject())).getString("alignment_source"));
    }
}
