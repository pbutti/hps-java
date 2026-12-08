package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;

import hep.physics.matrix.SymmetricMatrix;
import hep.physics.vec.BasicHep3Vector;
import hep.physics.vec.Hep3Vector;

import java.io.File;
import java.io.StringWriter;
import java.lang.reflect.Method;
import java.lang.reflect.Proxy;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.jdom.Document;
import org.jdom.Element;
import org.jdom.input.SAXBuilder;
import org.json.JSONObject;
import org.junit.BeforeClass;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.lcsim.event.RawTrackerHit;
import org.lcsim.event.base.BaseRawTrackerHit;
import org.lcsim.geometry.Detector;
import org.lcsim.geometry.FieldMap;
import org.lcsim.recon.tracking.digitization.sisim.SiTrackerHitStrip1D;
import org.lcsim.recon.tracking.digitization.sisim.TrackerHitType;

/** Unit tests of {@link SvtGeometryExportDriver} (no lcsim job, no conditions database). */
public class SvtGeometryExportDriverTests {

    /** Steering file shipped in hps-steering-files, located relative to the tracking module. */
    static final String STEERING = "../steering-files/src/main/resources/org/hps/steering/acts/SvtGeometryExport.lcsim";

    @Rule
    public TemporaryFolder tmp = new TemporaryFolder();

    static Detector det;
    static List<SensorGeometry> sensors;

    @BeforeClass
    public static void build() throws Exception {
        det = SvtTestDetectors.aligned();
        sensors = SvtGeometryExporter.extract(det);
    }

    @Test
    public void detectorChangedWritesTheExporterJson() throws Exception {
        File out = tmp.newFile("geo.json");
        SvtGeometryExportDriver driver = new SvtGeometryExportDriver();
        driver.setOutputFile(out.getPath());
        driver.detectorChanged(det);
        String written = new String(Files.readAllBytes(out.toPath()), StandardCharsets.UTF_8);
        assertEquals("driver output equals SvtGeometryExporter output", toJson(det), written);
        assertEquals(40, driver.getLastExport().size());
        assertEquals(40, parse(written).getJSONArray("sensors").length());
    }

    @Test
    public void detectorChangedRewritesTheFileForANewDetector() throws Exception {
        File out = tmp.newFile("geo.json");
        SvtGeometryExportDriver driver = new SvtGeometryExportDriver();
        driver.setOutputFile(out.getPath());
        driver.detectorChanged(det);
        Detector shifted = SvtTestDetectors.nominalWith(SvtTestDetectors.milleId(true, false, 3, 7), 0.25);
        driver.detectorChanged(shifted);
        JSONObject doc = parse(new String(Files.readAllBytes(out.toPath()), StandardCharsets.UTF_8));
        assertEquals("file describes the new detector", shifted.getDetectorName(), doc.getString("detector"));
    }

    /** FieldMap stub B(x,y,z) = (1e-4 x, -0.8 + 1e-5 z, 2e-4 y) Tesla, via a dynamic proxy. */
    static FieldMap stubField() {
        return (FieldMap) Proxy.newProxyInstance(FieldMap.class.getClassLoader(), new Class<?>[] {FieldMap.class},
                (proxy, m, args) -> {
                    if (!m.getName().equals("getField")) throw new UnsupportedOperationException(m.toString());
                    double[] p;
                    if (args[0] instanceof Hep3Vector) p = ((Hep3Vector) args[0]).v();
                    else p = (double[]) args[0];
                    double[] b = {1e-4 * p[0], -0.8 + 1e-5 * p[2], 2e-4 * p[1]};
                    if (m.getReturnType() == Hep3Vector.class) return new BasicHep3Vector(b);
                    if (m.getReturnType() == double[].class) return b;
                    if (args.length > 1 && args[1] instanceof double[]) {
                        System.arraycopy(b, 0, (double[]) args[1], 0, 3);
                        return null;
                    }
                    throw new UnsupportedOperationException(m.toString());
                });
    }

    @Test
    public void fieldSamplesAreWrittenForEveryPoint() throws Exception {
        StringWriter w = new StringWriter();
        SvtGeometryExportDriver.writeFieldSamples(stubField(), w);
        String[] lines = w.toString().split("\n");
        double[][] pts = SvtGeometryExportDriver.fieldSamplePoints();
        assertTrue("header line", lines[0].startsWith("#"));
        assertEquals("one line per sample point", pts.length, lines.length - 1);
        for (int i = 0; i < pts.length; ++i) {
            String[] f = lines[i + 1].trim().split("\\s+");
            assertEquals(6, f.length);
            double x = Double.parseDouble(f[0]), y = Double.parseDouble(f[1]), z = Double.parseDouble(f[2]);
            assertVec("point " + i, pts[i], new double[] {x, y, z}, 1e-3);
            assertEquals("Bx", 1e-4 * x, Double.parseDouble(f[3]), 1e-9);
            assertEquals("By", -0.8 + 1e-5 * z, Double.parseDouble(f[4]), 1e-8);
            assertEquals("Bz", 2e-4 * y, Double.parseDouble(f[5]), 1e-9);
        }
        // beam line from -600 to 1500 mm in 10 mm steps comes first
        assertEquals(-600.0, pts[0][2], 0.0);
        assertEquals(1500.0, pts[210][2], 0.0);
    }

    /** A strip hit placed at a known sensor-local point must come back with that local position. */
    @Test
    public void hitJsonContainsSensorLocalCoordinates() throws Exception {
        double[][] localPoints = {{1.234, 0.0, 0.0}, {-7.5, 2.0, 0.0}};
        for (SensorGeometry g : new SensorGeometry[] {sensors.get(0), sensors.get(13), sensors.get(30)}) {
            for (double[] local : localPoints) {
                double[] global = g.localToGlobal(local);
                List<RawTrackerHit> raw = new ArrayList<RawTrackerHit>();
                raw.add(new BaseRawTrackerHit(0, g.sensorId, new short[] {100, 200, 300, 200, 100, 50}, null,
                        g.sensor));
                SymmetricMatrix cov = new SymmetricMatrix(3);
                for (int i = 0; i < 3; ++i) cov.setElement(i, i, 1e-4);
                SiTrackerHitStrip1D hit = new SiTrackerHitStrip1D(new BasicHep3Vector(global), cov, 1e-5, 12.5, raw,
                        new TrackerHitType(TrackerHitType.CoordinateSystem.GLOBAL, TrackerHitType.MeasurementType.STRIP_1D));
                JSONObject j = new JSONObject(SvtGeometryExportDriver.hitToJson(hit, 3));
                String what = label(g) + " local " + java.util.Arrays.toString(local);
                assertEquals(what, 3, j.getInt("index"));
                assertEquals(what, g.sensorId, j.getLong("cell_id"));
                assertEquals(what, g.name, j.getString("sensor"));
                assertEquals(what, g.layer, j.getInt("layer"));
                assertEquals(what, g.module, j.getInt("module"));
                assertVec(what + " global", global, vec(j.getJSONArray("global")), 1e-9);
                assertVec(what + " local", local, vec(j.getJSONArray("local")), 1e-9);
                assertEquals(what, 12.5, j.getDouble("time"), 1e-12);
                assertEquals(what, 1, j.getInt("nstrips"));
            }
        }
    }

    /** Every parameter in the shipped steering file must map onto a setter of the driver it configures. */
    @Test
    public void steeringFileMatchesDriverSetters() throws Exception {
        File f = new File(System.getProperty("basedir", "."), STEERING);
        assertTrue("steering file present: " + f, f.isFile());
        Document doc = new SAXBuilder().build(f);
        Element drivers = doc.getRootElement().getChild("drivers");
        List<String> executed = new ArrayList<String>();
        for (Object o : doc.getRootElement().getChild("execute").getChildren("driver")) {
            executed.add(((Element) o).getAttributeValue("name"));
        }
        boolean foundExporter = false;
        for (Object o : drivers.getChildren("driver")) {
            Element d = (Element) o;
            assertTrue("driver " + d.getAttributeValue("name") + " is executed",
                    executed.contains(d.getAttributeValue("name")));
            Class<?> cls = Class.forName(d.getAttributeValue("type"));
            foundExporter |= cls == SvtGeometryExportDriver.class;
            for (Object p : d.getChildren()) {
                String param = ((Element) p).getName();
                String setter = "set" + Character.toUpperCase(param.charAt(0)) + param.substring(1);
                boolean ok = false;
                for (Method m : cls.getMethods()) {
                    ok |= m.getName().equals(setter) && m.getParameterCount() == 1;
                }
                assertTrue(cls.getSimpleName() + " has a setter for steering parameter '" + param + "'", ok);
            }
        }
        assertTrue("steering configures SvtGeometryExportDriver", foundExporter);
    }
}
