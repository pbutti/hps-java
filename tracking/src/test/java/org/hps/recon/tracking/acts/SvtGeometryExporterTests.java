package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;

import hep.physics.vec.BasicHep3Vector;

import java.io.File;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Scanner;
import java.util.Set;
import java.util.TreeSet;

import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.json.JSONArray;
import org.json.JSONObject;
import org.junit.BeforeClass;
import org.junit.Test;
import org.lcsim.geometry.Detector;
import org.lcsim.geometry.IDDecoder;

/**
 * Unit tests of {@link SvtGeometryExporter} on the 2021 detector built from its
 * compact description (no conditions database, no network).
 *
 * <p>The golden-file test compares the export with
 * {@code src/test/resources/org/hps/recon/tracking/acts/HPS_Run2021Pass2FEE_svt_geometry.json}.
 * After an intentional geometry change, regenerate it with
 * {@code mvn test -pl tracking -Dtest=SvtGeometryExporterTests -Dhps.acts.updateGolden=true}.
 */
public class SvtGeometryExporterTests {

    static final String GOLDEN = "/org/hps/recon/tracking/acts/HPS_Run2021Pass2FEE_svt_geometry.json";

    static Detector alignedDet;
    static List<SensorGeometry> aligned;
    static List<SensorGeometry> nominal;

    @BeforeClass
    public static void build() throws Exception {
        alignedDet = SvtTestDetectors.aligned();
        aligned = SvtGeometryExporter.extract(alignedDet);
        nominal = SvtGeometryExporter.extract(SvtTestDetectors.nominal());
    }

    // ---------------------------------------------------------------- inventory and identifiers

    @Test
    public void sensorInventory() {
        assertEquals("2019+ SVT has 40 sensors", 40, aligned.size());
        Set<String> names = new HashSet<String>();
        Set<String> layerModule = new HashSet<String>();
        Map<Integer, Set<Integer>> modulesPerLayer = new HashMap<Integer, Set<Integer>>();
        for (SensorGeometry g : aligned) {
            assertTrue("unique name " + g.name, names.add(g.name));
            assertTrue("unique (layer, module) " + label(g), layerModule.add(g.layer + "/" + g.module));
            modulesPerLayer.computeIfAbsent(g.layer, k -> new TreeSet<Integer>()).add(g.module);
            assertEquals("top <=> even module number " + label(g), g.top, g.module % 2 == 0);
        }
        for (int layer = 1; layer <= 14; ++layer) {
            Set<Integer> expected = new TreeSet<Integer>();
            expected.add(0);
            expected.add(1);
            if (layer >= 9) {
                expected.add(2);
                expected.add(3);
            }
            assertEquals("modules in layer " + layer, expected, modulesPerLayer.get(layer));
        }
    }

    @Test
    public void sortedByLayerThenModule() {
        for (int i = 1; i < aligned.size(); ++i) {
            SensorGeometry a = aligned.get(i - 1), b = aligned.get(i);
            assertTrue("order " + label(a) + " before " + label(b),
                    a.layer < b.layer || (a.layer == b.layer && a.module < b.module));
        }
    }

    @Test
    public void sensorIdDecodesToLayerAndModule() {
        IDDecoder dec = alignedDet.getSubdetector("Tracker").getIDDecoder();
        int system = alignedDet.getSubdetector("Tracker").getSystemID();
        for (SensorGeometry g : aligned) {
            dec.setID(g.sensorId);
            assertEquals("system of " + label(g), system, dec.getValue("system"));
            assertEquals("layer of " + label(g), g.layer, dec.getValue("layer"));
            assertEquals("module of " + label(g), g.module, dec.getValue("module"));
        }
    }

    @Test
    public void millepedeIdsAreOneToTwentyPerHalf() {
        for (boolean top : new boolean[] {true, false}) {
            Set<Integer> ids = new TreeSet<Integer>();
            for (SensorGeometry g : aligned) {
                if (g.top == top) assertTrue("unique millepede id " + label(g), ids.add(g.millepedeId));
            }
            Set<Integer> expected = new TreeSet<Integer>();
            for (int i = 1; i <= 20; ++i) expected.add(i);
            assertEquals((top ? "top" : "bottom") + " millepede ids", expected, ids);
        }
    }

    // ---------------------------------------------------------------- frames and layout

    @Test
    public void framesAreOrthonormalAndRightHanded() {
        for (List<SensorGeometry> geo : java.util.Arrays.asList(aligned, nominal)) {
            for (SensorGeometry g : geo) {
                double[][] a = axes(g);
                for (int i = 0; i < 3; ++i) {
                    assertEquals("unit axis " + i + " " + label(g), 1.0, norm(a[i]), 1e-12);
                    for (int j = i + 1; j < 3; ++j) {
                        assertEquals("orthogonal " + i + j + " " + label(g), 0.0, dot(a[i], a[j]), 1e-12);
                    }
                }
                assertEquals("right-handed (u x v = w) " + label(g), 1.0, dot(cross(g.u, g.v), g.w), 1e-12);
            }
        }
    }

    @Test
    public void topBottomAndLayerOrderingAlongBeam() {
        for (SensorGeometry g : aligned) {
            assertEquals("top sensors at y > 0 " + label(g), g.top, g.translation[1] > 0);
        }
        for (boolean top : new boolean[] {true, false}) {
            for (int layer = 1; layer < 14; ++layer) {
                double maxZ = -1e9, minZnext = 1e9;
                for (SensorGeometry g : aligned) {
                    if (g.top != top) continue;
                    if (g.layer == layer) maxZ = Math.max(maxZ, g.translation[2]);
                    if (g.layer == layer + 1) minZnext = Math.min(minZnext, g.translation[2]);
                }
                assertTrue("z(L" + layer + ") < z(L" + (layer + 1) + ") " + (top ? "top" : "bottom"),
                        maxZ < minZnext);
            }
        }
    }

    @Test
    public void sensorTypes() {
        for (SensorGeometry g : aligned) {
            assertEquals("thin sensors are exactly L1-L4 " + label(g), g.layer <= 4, g.thin);
            if (g.thin) {
                assertEquals("thin pitch " + label(g), 0.055, g.readoutPitch, 1e-12);
                assertEquals("thin strips " + label(g), 510, g.nReadoutStrips);
                assertEquals("thin thickness " + label(g), 0.200, g.thickness, 1e-9);
            } else {
                assertEquals("pitch " + label(g), 0.060, g.readoutPitch, 1e-12);
                assertEquals("sense pitch " + label(g), 0.030, g.sensePitch, 1e-12);
                assertEquals("strips " + label(g), 639, g.nReadoutStrips);
                assertEquals("thickness " + label(g), 0.320, g.thickness, 1e-9);
            }
            assertTrue("positive extents " + label(g), g.width > 0 && g.length > 0);
            assertTrue("strips fit in the sensor " + label(g),
                    g.nReadoutStrips * g.readoutPitch <= Math.max(g.width, g.length));
            assertTrue("positive X0 fraction " + label(g), g.thicknessX0 > 0 && g.thicknessX0 < 0.01);
            assertEquals("side " + label(g), g.module < 2 ? "ELECTRON" : "POSITRON", g.side);
        }
    }

    @Test
    public void axialStereoPatternAndNominalStereoAngles() {
        for (SensorGeometry g : nominal) {
            // HpsSiSensor rule: top odd layers and bottom even layers are axial
            boolean expectedAxial = g.top ? (g.layer % 2 == 1) : (g.layer % 2 == 0);
            assertEquals("axial pattern " + label(g), expectedAxial, g.axial);
            double angle = Math.acos(Math.min(1.0, Math.abs(g.u[1])));  // measured direction w.r.t. y
            double expected = g.axial ? 0.0 : (g.layer <= 8 ? 0.100 : 0.050);
            assertEquals("nominal stereo angle " + label(g), expected, angle, 1e-9);
        }
        for (SensorGeometry g : aligned) {  // alignment rotations are small
            double angle = Math.acos(Math.min(1.0, Math.abs(g.u[1])));
            double expected = g.axial ? 0.0 : (g.layer <= 8 ? 0.100 : 0.050);
            assertEquals("aligned stereo angle " + label(g), expected, angle, 5e-3);
        }
    }

    @Test
    public void sensorsAreTiltedByAbout30mrad() {
        for (SensorGeometry g : nominal) {
            double tilt = Math.acos(Math.abs(g.w[2]));
            assertEquals("nominal tilt of the normal w.r.t. the beam " + label(g), 0.0304, tilt, 0.001);
        }
    }

    // ---------------------------------------------------------------- consistency with hps-java code paths

    @Test
    public void localToGlobalMatchesLcsimTransform() {
        double[][] pts = {{0, 0, 0}, {10.5, -3.25, 0.1}, {-17.0, 20.0, -0.16}, {1, 1, 1}};
        for (SensorGeometry g : aligned) {
            for (double[] p : pts) {
                double[] lcsim = g.sensor.getGeometry().transformLocalToGlobal(new BasicHep3Vector(p)).v();
                assertVec("local->global " + label(g), lcsim, g.localToGlobal(p), 1e-9);
                assertVec("round trip " + label(g), p, g.globalToLocal(g.localToGlobal(p)), 1e-9);
                double[] back = g.sensor.getGeometry().transformGlobalToLocal(new BasicHep3Vector(lcsim)).v();
                assertVec("global->local vs lcsim " + label(g), back, g.globalToLocal(lcsim), 1e-9);
            }
        }
    }

    /** SiStripPlane (used by the Kalman material model) must agree with the sensor frame, in the detector frame. */
    @Test
    public void siStripPlaneAgreesWithSensorFrame() {
        for (SensorGeometry g : aligned) {
            assertEquals("plane normal parallel to w " + label(g), 1.0, Math.abs(dot(g.planeNormal, g.w)), 1e-9);
            assertEquals("plane measured dir = u " + label(g), 1.0, dot(g.planeMeasuredDir, g.u), 1e-9);
            assertEquals("plane unmeasured dir = v " + label(g), 1.0, dot(g.planeUnmeasuredDir, g.v), 1e-9);
        }
    }

    /**
     * Documents a known hps-java quirk: SiStripPlane.setOrigin() rotates the sensor position to the
     * tracking frame but adds the p-side offset (thickness/2 along the local normal) without rotating
     * it, so the offset ends up along tracking z = detector y instead of along w. This is why
     * plane_origin is not exported. If MaterialSupervisor gets fixed, this test fails: then expect
     * (origin - translation) parallel to w instead.
     */
    @Test
    public void siStripPlaneOriginQuirkIsAsDocumented() {
        for (SensorGeometry g : aligned) {
            double[] d = sub(g.planeOrigin, g.translation);
            assertEquals("offset only along global y, x " + label(g), 0.0, d[0], 1e-9);
            assertEquals("offset only along global y, z " + label(g), 0.0, d[2], 1e-9);
            assertEquals("offset = thickness/2 " + label(g), g.thickness / 2, Math.abs(d[1]), 1e-9);
        }
    }

    @Test
    public void planeOriginIsNotExported() throws Exception {
        JSONObject s = parse(toJson(alignedDet)).getJSONArray("sensors").getJSONObject(0);
        assertFalse("plane_origin must not be exported (frame bug in SiStripPlane)", s.has("plane_origin"));
    }

    // ---------------------------------------------------------------- JSON

    @Test
    public void jsonRoundTripIsExact() throws Exception {
        String json = toJson(alignedDet);
        JSONObject doc = parse(json);
        assertEquals(SvtGeometryExporter.FORMAT_VERSION, doc.getInt("format_version"));
        assertEquals(alignedDet.getDetectorName(), doc.getString("detector"));
        assertEquals("compact", doc.getString("alignment_source"));
        assertEquals("mm", doc.getJSONObject("units").getString("length"));
        JSONArray sensors = doc.getJSONArray("sensors");
        assertEquals(aligned.size(), sensors.length());
        for (int i = 0; i < sensors.length(); ++i) {
            JSONObject s = sensors.getJSONObject(i);
            SensorGeometry g = aligned.get(i);
            assertEquals(g.name, s.getString("name"));
            assertEquals(g.sensorId, s.getLong("sensor_id"));
            assertEquals(g.layer, s.getInt("layer"));
            assertEquals(g.module, s.getInt("module"));
            assertEquals(g.millepedeId, s.getInt("millepede_id"));
            assertEquals(g.top, s.getBoolean("top"));
            assertEquals(g.axial, s.getBoolean("axial"));
            assertEquals(g.thin, s.getBoolean("thin"));
            assertEquals(g.side, s.getString("side"));
            assertVec("translation", g.translation, vec(s.getJSONArray("translation")), 0.0);
            assertVec("u", g.u, vec(s.getJSONArray("u")), 0.0);
            assertVec("v", g.v, vec(s.getJSONArray("v")), 0.0);
            assertVec("w", g.w, vec(s.getJSONArray("w")), 0.0);
            assertVec("plane_normal", g.planeNormal, vec(s.getJSONArray("plane_normal")), 0.0);
            assertEquals(g.width, s.getDouble("width"), 0.0);
            assertEquals(g.length, s.getDouble("length"), 0.0);
            assertEquals(g.thickness, s.getDouble("thickness"), 0.0);
            assertEquals(g.thicknessX0, s.getDouble("thickness_x0"), 0.0);
            assertEquals(g.readoutPitch, s.getDouble("readout_pitch"), 0.0);
            assertEquals(g.nReadoutStrips, s.getInt("n_readout_strips"));
        }
    }

    @Test
    public void exportIsDeterministic() throws Exception {
        assertEquals("same detector exported twice", toJson(alignedDet), toJson(alignedDet));
        // an independent build of the same compact gives the same geometry
        List<SensorGeometry> again = SvtGeometryExporter.extract(SvtTestDetectors.aligned());
        assertSameGeometry("rebuilt detector", aligned, again, 1e-12, 1e-12);
    }

    @Test(expected = IllegalArgumentException.class)
    public void nonFiniteNumbersAreRejected() {
        SvtGeometryExporter.num(Double.NaN);
    }

    @Test
    public void alignmentSourceFollowsSystemProperty() {
        String old = System.getProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);
        try {
            System.clearProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);
            assertEquals("compact", SvtGeometryExporter.alignmentSource());
            System.setProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY, "true");
            assertEquals("database", SvtGeometryExporter.alignmentSource());
        } finally {
            if (old == null) System.clearProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY);
            else System.setProperty(SvtGeometryExporter.DB_ALIGNMENT_PROPERTY, old);
        }
    }

    // ---------------------------------------------------------------- golden-file regression

    @Test
    public void matchesGoldenFile() throws Exception {
        String json = toJson(alignedDet);
        if (Boolean.getBoolean("hps.acts.updateGolden")) {
            File f = new File(System.getProperty("basedir", "."), "src/test/resources" + GOLDEN);
            f.getParentFile().mkdirs();
            Files.write(f.toPath(), json.getBytes(StandardCharsets.UTF_8));
            System.out.println("updated golden file " + f);
        }
        String golden;
        if (Boolean.getBoolean("hps.acts.updateGolden")) {
            golden = new String(Files.readAllBytes(
                    new File(System.getProperty("basedir", "."), "src/test/resources" + GOLDEN).toPath()),
                    StandardCharsets.UTF_8);
        } else {
            try (InputStream in = getClass().getResourceAsStream(GOLDEN)) {
                assertNotNull("golden file missing: " + GOLDEN + " (generate with -Dhps.acts.updateGolden=true)",
                        in);
                golden = new Scanner(in, "UTF-8").useDelimiter("\\A").next();
            }
        }
        JSONObject exp = parse(golden), act = parse(json);
        assertEquals("format_version", exp.getInt("format_version"), act.getInt("format_version"));
        assertEquals("sensor count", exp.getJSONArray("sensors").length(), act.getJSONArray("sensors").length());
        // the test detector name carries a "_testN" suffix that depends on the test order
        assertTrue(act.getString("detector").startsWith(SvtTestDetectors.DETECTOR));
        exp.remove("detector");
        act.remove("detector");
        assertJsonEquals("", exp, act, 1e-9);
    }

    /** Recursive comparison: same keys and array lengths, numbers within tol, everything else equal. */
    static void assertJsonEquals(String where, Object e, Object a, double tol) {
        if (e instanceof JSONObject) {
            assertTrue(where + " is an object", a instanceof JSONObject);
            JSONObject eo = (JSONObject) e, ao = (JSONObject) a;
            assertEquals("keys of " + where, new TreeSet<String>(eo.keySet()), new TreeSet<String>(ao.keySet()));
            String name = eo.has("name") ? "[" + eo.get("name") + "]" : "";
            for (String k : eo.keySet()) assertJsonEquals(where + name + "." + k, eo.get(k), ao.get(k), tol);
        } else if (e instanceof JSONArray) {
            assertTrue(where + " is an array", a instanceof JSONArray);
            JSONArray ea = (JSONArray) e, aa = (JSONArray) a;
            assertEquals("length of " + where, ea.length(), aa.length());
            for (int i = 0; i < ea.length(); ++i) assertJsonEquals(where + "[" + i + "]", ea.get(i), aa.get(i), tol);
        } else if (e instanceof Number && !(e instanceof Integer) && !(e instanceof Long)) {
            assertTrue(where + " is a number", a instanceof Number);
            assertEquals(where, ((Number) e).doubleValue(), ((Number) a).doubleValue(), tol);
        } else {
            assertEquals(where, e.toString(), a.toString());
        }
    }
}
