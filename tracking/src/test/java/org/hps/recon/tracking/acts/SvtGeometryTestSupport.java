package org.hps.recon.tracking.acts;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.io.IOException;
import java.io.StringWriter;
import java.util.List;

import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.json.JSONArray;
import org.json.JSONObject;
import org.lcsim.geometry.Detector;

/** Small vector/assertion/JSON helpers shared by the SVT geometry export tests. */
final class SvtGeometryTestSupport {

    private SvtGeometryTestSupport() {
    }

    static double dot(double[] a, double[] b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    static double[] sub(double[] a, double[] b) {
        return new double[] {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    static double[] scale(double[] a, double s) {
        return new double[] {a[0] * s, a[1] * s, a[2] * s};
    }

    static double[] cross(double[] a, double[] b) {
        return new double[] {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    static double norm(double[] a) {
        return Math.sqrt(dot(a, a));
    }

    static double[][] axes(SensorGeometry g) {
        return new double[][] {g.u, g.v, g.w};
    }

    static String label(SensorGeometry g) {
        return String.format("L%d m%d (%s, mpid %d)", g.layer, g.module, g.top ? "top" : "bottom", g.millepedeId);
    }

    static void assertVec(String msg, double[] expected, double[] actual, double tol) {
        assertEquals(msg + " size", expected.length, actual.length);
        for (int i = 0; i < expected.length; ++i) {
            assertEquals(msg + " [" + i + "]", expected[i], actual[i], tol);
        }
    }

    static double[] vec(JSONArray a) {
        assertEquals("3-vector expected", 3, a.length());
        return new double[] {a.getDouble(0), a.getDouble(1), a.getDouble(2)};
    }

    /**
     * Rotation angle (rad) between two orthonormal frames, numerically stable for tiny angles:
     * for R = Y X^T, sum_i x_i x y_i = 2 sin(theta) n and sum_i x_i . y_i = 1 + 2 cos(theta).
     */
    static double frameAngle(SensorGeometry a, SensorGeometry b) {
        double[][] x = axes(a), y = axes(b);
        double trace = 0;
        double[] s = {0, 0, 0};
        for (int i = 0; i < 3; ++i) {
            trace += dot(x[i], y[i]);
            double[] c = cross(x[i], y[i]);
            for (int k = 0; k < 3; ++k) s[k] += c[k];
        }
        return Math.atan2(norm(s) / 2, (trace - 1) / 2);
    }

    /** Max |translation| and max frame-rotation difference between two exports (same order). */
    static double[] maxDifference(List<SensorGeometry> a, List<SensorGeometry> b) {
        assertEquals("sensor count", a.size(), b.size());
        double dt = 0, dr = 0;
        for (int i = 0; i < a.size(); ++i) {
            assertEquals("same sensor order", a.get(i).name, b.get(i).name);
            dt = Math.max(dt, norm(sub(a.get(i).translation, b.get(i).translation)));
            dr = Math.max(dr, frameAngle(a.get(i), b.get(i)));
        }
        return new double[] {dt, dr};
    }

    static void assertSameGeometry(String msg, List<SensorGeometry> a, List<SensorGeometry> b, double tolMm,
            double tolRad) {
        double[] d = maxDifference(a, b);
        assertTrue(msg + ": max |dt| = " + d[0] + " mm", d[0] <= tolMm);
        assertTrue(msg + ": max rotation = " + d[1] + " rad", d[1] <= tolRad);
    }

    static String toJson(Detector det) throws IOException {
        StringWriter w = new StringWriter();
        SvtGeometryExporter.export(det, w);
        return w.toString();
    }

    static JSONObject parse(String json) {
        return new JSONObject(json);
    }
}
