package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.jdom.Document;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Tests that the exported geometry follows the alignment (millepede) constants
 * of the compact description: nominal vs aligned geometry, the effect of single
 * constants, support structures, and the "nominal geometry + constants" path that
 * a later C++ alignment step (constants from the conditions database) relies on.
 *
 * <p>Millepede id = half (1 top, 2 bottom) * 10000 + type (1 translation, 2
 * rotation) * 1000 + dim (1,2,3 = sensor u,v,w) * 100 + number. Numbers 1-20 are
 * sensors (exported as millepede_id), 61-67 module supports, 80/90 the front/back
 * U-channels.
 */
public class SvtGeometryAlignmentTests {

    static final double DT = 0.05;   // mm
    static final double DR = 1e-3;   // rad

    static List<SensorGeometry> nominal;
    static List<SensorGeometry> aligned;
    static Document compact;

    @BeforeClass
    public static void build() throws Exception {
        compact = SvtTestDetectors.compact(SvtTestDetectors.DETECTOR);
        nominal = SvtGeometryExporter.extract(SvtTestDetectors.nominal());
        aligned = SvtGeometryExporter.extract(SvtTestDetectors.aligned());
    }

    static List<SensorGeometry> nominalWith(int id, double value) throws Exception {
        return SvtGeometryExporter.extract(SvtTestDetectors.nominalWith(id, value));
    }

    static boolean moved(SensorGeometry a, SensorGeometry b) {
        return norm(sub(a.translation, b.translation)) > 1e-12 || frameAngle(a, b) > 1e-12;
    }

    static List<Integer> movedIndices(List<SensorGeometry> ref, List<SensorGeometry> geo) {
        List<Integer> out = new ArrayList<Integer>();
        for (int i = 0; i < ref.size(); ++i) {
            if (moved(ref.get(i), geo.get(i))) out.add(i);
        }
        return out;
    }

    static int indexOf(boolean top, int millepedeId) {
        for (int i = 0; i < nominal.size(); ++i) {
            if (nominal.get(i).top == top && nominal.get(i).millepedeId == millepedeId) return i;
        }
        throw new IllegalArgumentException("no sensor with millepede id " + millepedeId + " top=" + top);
    }

    /** Evaluate the "a + b - -c" sums used for millepede constants in compact files. */
    static double evaluateSum(String expr) {
        Matcher m = Pattern.compile("\\s*([+-]?)\\s*([+-]?\\d+(?:\\.\\d*)?(?:[eE][+-]?\\d+)?)").matcher(expr);
        double sum = 0;
        int pos = 0;
        while (pos < expr.trim().length() && m.find(pos) && m.start() == pos) {
            double v = Double.parseDouble(m.group(2));
            sum += "-".equals(m.group(1)) ? -v : v;
            pos = m.end();
        }
        assertEquals("fully parsed: '" + expr + "'", expr.length(), pos);
        return sum;
    }

    /** Sensors (half, millepede id) chosen to cover thin L1-L4, L5-L8 and hole/slot L9-L14 in both halves. */
    static final Object[][] SAMPLE_SENSORS = {{true, 1}, {false, 4}, {true, 5}, {false, 8}, {true, 12}, {false, 19}};

    // ---------------------------------------------------------------- nominal vs aligned

    @Test
    public void compactHasAllSixParametersForEveryStructure() {
        Map<Integer, String> c = SvtTestDetectors.constants(compact);
        List<Integer> numbers = new ArrayList<Integer>();
        for (int n = 1; n <= 22; ++n) numbers.add(n);
        for (int n = 61; n <= 67; ++n) numbers.add(n);
        numbers.add(80);
        numbers.add(90);
        for (boolean top : new boolean[] {true, false})
            for (boolean rot : new boolean[] {false, true})
                for (int dim = 1; dim <= 3; ++dim)
                    for (int n : numbers) {
                        int id = SvtTestDetectors.milleId(top, rot, dim, n);
                        assertTrue("constant " + id + " present", c.containsKey(id));
                    }
        assertEquals("no unexpected constants", 2 * 2 * 3 * numbers.size(), c.size());
    }

    @Test
    public void alignmentMovesEverySensorByAPlausibleAmount() {
        for (int i = 0; i < nominal.size(); ++i) {
            SensorGeometry n = nominal.get(i), a = aligned.get(i);
            double dt = norm(sub(n.translation, a.translation)), dr = frameAngle(n, a);
            assertTrue("aligned differs from nominal " + label(n), dt > 1e-6 || dr > 1e-7);
            assertTrue("alignment shift < 3 mm " + label(n) + ": " + dt, dt < 3.0);
            assertTrue("alignment rotation < 10 mrad " + label(n) + ": " + dr, dr < 0.010);
        }
    }

    /**
     * The workflow for a later C++ alignment step: nominal geometry (all constants 0) plus
     * numeric constants must reproduce the aligned geometry. Also checks that the arithmetic
     * expressions in the compact file are evaluated as plain sums.
     */
    @Test
    public void nominalPlusNumericConstantsReproducesAlignedGeometry() throws Exception {
        Map<Integer, String> numeric = new LinkedHashMap<Integer, String>();
        int nExpressions = 0;
        for (Map.Entry<Integer, String> e : SvtTestDetectors.constants(compact).entrySet()) {
            if (e.getValue().matches(".*\\d\\s*[+-].*")) ++nExpressions;
            numeric.put(e.getKey(), Double.toString(evaluateSum(e.getValue())));
        }
        assertTrue("the reference compact uses expressions (" + nExpressions + ")", nExpressions > 10);
        List<SensorGeometry> rebuilt = SvtGeometryExporter.extract(SvtTestDetectors.nominalWith(numeric));
        assertSameGeometry("nominal + numeric constants vs aligned", aligned, rebuilt, 1e-9, 1e-12);
    }

    @Test
    public void expressionAndNumberGiveTheSameGeometry() throws Exception {
        int id = SvtTestDetectors.milleId(true, false, 1, 5);
        Map<Integer, String> expr = new LinkedHashMap<Integer, String>();
        expr.put(id, "0.0 + 0.03 - -0.02");
        List<SensorGeometry> a = SvtGeometryExporter.extract(SvtTestDetectors.nominalWith(expr));
        List<SensorGeometry> b = nominalWith(id, 0.05);
        assertSameGeometry("'0.0 + 0.03 - -0.02' vs 0.05", a, b, 1e-12, 1e-12);
    }

    // ---------------------------------------------------------------- sensor-level constants

    @Test
    public void sensorTranslationMovesOnlyThatSensorAlongItsLocalAxis() throws Exception {
        for (Object[] s : SAMPLE_SENSORS) {
            boolean top = (Boolean) s[0];
            int mpid = (Integer) s[1];
            int idx = indexOf(top, mpid);
            for (int dim = 1; dim <= 3; ++dim) {
                List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(top, false, dim, mpid), DT);
                SensorGeometry before = nominal.get(idx), after = geo.get(idx);
                String what = label(before) + " translation dim " + dim;
                assertEquals(what + ": only this sensor moves", java.util.Collections.singletonList(idx),
                        movedIndices(nominal, geo));
                assertVec(what + ": shift = +delta * local axis", scale(axes(before)[dim - 1], DT),
                        sub(after.translation, before.translation), 1e-9);
                assertEquals(what + ": orientation unchanged", 0.0, frameAngle(before, after), 1e-12);
            }
        }
    }

    @Test
    public void sensorRotationTurnsTheFrameAboutItsOwnAxis() throws Exception {
        for (Object[] s : SAMPLE_SENSORS) {
            boolean top = (Boolean) s[0];
            int mpid = (Integer) s[1];
            int idx = indexOf(top, mpid);
            for (int dim = 1; dim <= 3; ++dim) {
                List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(top, true, dim, mpid), DR);
                SensorGeometry before = nominal.get(idx), after = geo.get(idx);
                String what = label(before) + " rotation dim " + dim;
                assertEquals(what + ": only this sensor moves", java.util.Collections.singletonList(idx),
                        movedIndices(nominal, geo));
                assertVec(what + ": centre fixed", before.translation, after.translation, 1e-9);
                assertEquals(what + ": angle", DR, frameAngle(before, after), 1e-9);
                // active right-handed rotation by +DR about the local axis (Rodrigues formula)
                double[] a = axes(before)[dim - 1];
                double c = Math.cos(DR), sn = Math.sin(DR);
                for (int k = 0; k < 3; ++k) {
                    double[] b = axes(before)[k];
                    double[] axb = cross(a, b);
                    double ab = dot(a, b);
                    double[] exp = new double[3];
                    for (int j = 0; j < 3; ++j) exp[j] = b[j] * c + axb[j] * sn + a[j] * ab * (1 - c);
                    assertVec(what + ": axis " + (k + 1), exp, axes(after)[k], 1e-9);
                }
            }
        }
    }

    @Test
    public void everySensorRespondsToItsOwnMillepedeId() throws Exception {
        for (SensorGeometry s : nominal) {
            int idx = indexOf(s.top, s.millepedeId);
            List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(s.top, false, 3, s.millepedeId), DT);
            assertEquals("only " + label(s) + " moves", java.util.Collections.singletonList(idx),
                    movedIndices(nominal, geo));
            assertVec(label(s) + " moves along w", scale(s.w, DT), sub(geo.get(idx).translation, s.translation),
                    1e-9);
        }
    }

    @Test
    public void unusedSensorNumbersHaveNoEffect() throws Exception {
        for (boolean top : new boolean[] {true, false}) {
            for (int n : new int[] {21, 22}) {
                List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(top, false, 1, n), DT);
                assertTrue("millepede number " + n + " moves nothing", movedIndices(nominal, geo).isEmpty());
            }
        }
    }

    @Test
    public void translationsAreLinearAndIndependent() throws Exception {
        int idA = SvtTestDetectors.milleId(true, false, 1, 5), idB = SvtTestDetectors.milleId(false, false, 2, 12);
        int ia = indexOf(true, 5), ib = indexOf(false, 12);
        List<SensorGeometry> one = nominalWith(idA, DT), two = nominalWith(idA, 2 * DT);
        assertVec("linear in delta", scale(sub(one.get(ia).translation, nominal.get(ia).translation), 2),
                sub(two.get(ia).translation, nominal.get(ia).translation), 1e-12);
        Map<Integer, String> both = new LinkedHashMap<Integer, String>();
        both.put(idA, Double.toString(DT));
        both.put(idB, Double.toString(DT));
        List<SensorGeometry> ab = SvtGeometryExporter.extract(SvtTestDetectors.nominalWith(both));
        List<SensorGeometry> b = nominalWith(idB, DT);
        assertVec("A unaffected by B", one.get(ia).translation, ab.get(ia).translation, 1e-12);
        assertVec("B unaffected by A", b.get(ib).translation, ab.get(ib).translation, 1e-12);
    }

    @Test
    public void halvesAreIndependent() throws Exception {
        for (boolean top : new boolean[] {true, false}) {
            Map<Integer, String> half = new LinkedHashMap<Integer, String>();
            for (int id : SvtTestDetectors.constants(compact).keySet()) {
                if ((id / 10000 == 1) == top) half.put(id, (id / 1000) % 10 == 1 ? "0.1" : "0.002");
            }
            List<SensorGeometry> geo = SvtGeometryExporter.extract(SvtTestDetectors.nominalWith(half));
            for (int i = 0; i < nominal.size(); ++i) {
                SensorGeometry s = nominal.get(i);
                assertEquals((top ? "top" : "bottom") + " constants: " + label(s) + " moves?", s.top == top,
                        moved(s, geo.get(i)));
            }
        }
    }

    // ---------------------------------------------------------------- support structures

    static Set<Integer> expectedGroup(boolean top, int number) {
        Set<Integer> out = new TreeSet<Integer>();
        for (int i = 0; i < nominal.size(); ++i) {
            SensorGeometry s = nominal.get(i);
            if (s.top != top) continue;
            boolean in;
            if (number == 80) in = s.layer <= 8;
            else if (number == 90) in = s.layer >= 9;
            else in = s.layer == 2 * (number - 60) - 1 || s.layer == 2 * (number - 60);
            if (in) out.add(i);
        }
        return out;
    }

    @Test
    public void supportTranslationsMoveTheirSensorsRigidly() throws Exception {
        int[] supports = {61, 62, 63, 64, 65, 66, 67, 80, 90};
        for (boolean top : new boolean[] {true, false}) {
            for (int number : supports) {
                for (int dim = 1; dim <= 3; ++dim) {
                    List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(top, false, dim, number), DT);
                    String what = (top ? "top" : "bottom") + " support " + number + " dim " + dim;
                    Set<Integer> group = expectedGroup(top, number);
                    assertFalse(what + ": non-empty group", group.isEmpty());
                    assertEquals(what + ": moved sensors", group, new TreeSet<Integer>(movedIndices(nominal, geo)));
                    double[] first = null;
                    for (int i : group) {
                        double[] d = sub(geo.get(i).translation, nominal.get(i).translation);
                        assertEquals(what + ": |shift| " + label(nominal.get(i)), DT, norm(d), 1e-9);
                        assertEquals(what + ": no rotation", 0.0, frameAngle(nominal.get(i), geo.get(i)), 1e-12);
                        if (first == null) first = d;
                        assertVec(what + ": same shift for all sensors", first, d, 1e-9);
                    }
                }
            }
        }
    }

    @Test
    public void supportRotationsAreRigidBodyMotions() throws Exception {
        for (boolean top : new boolean[] {true, false}) {
            for (int number : new int[] {61, 80, 90}) {
                for (int dim = 1; dim <= 3; ++dim) {
                    List<SensorGeometry> geo = nominalWith(SvtTestDetectors.milleId(top, true, dim, number), DR);
                    String what = (top ? "top" : "bottom") + " support " + number + " rotation dim " + dim;
                    Set<Integer> group = expectedGroup(top, number);
                    assertEquals(what + ": moved sensors", group, new TreeSet<Integer>(movedIndices(nominal, geo)));
                    List<Integer> g = new ArrayList<Integer>(group);
                    for (int i : g) {
                        assertEquals(what + ": rotation angle " + label(nominal.get(i)), DR,
                                frameAngle(nominal.get(i), geo.get(i)), 1e-9);
                    }
                    // distances between sensor centres are preserved
                    for (int x = 0; x < g.size(); ++x) {
                        for (int y = x + 1; y < g.size(); ++y) {
                            double d0 = norm(sub(nominal.get(g.get(x)).translation, nominal.get(g.get(y)).translation));
                            double d1 = norm(sub(geo.get(g.get(x)).translation, geo.get(g.get(y)).translation));
                            assertEquals(what + ": rigid distance", d0, d1, 1e-9);
                        }
                    }
                }
            }
        }
    }
}
