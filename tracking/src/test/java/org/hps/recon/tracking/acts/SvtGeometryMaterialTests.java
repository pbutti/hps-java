package org.hps.recon.tracking.acts;

import static org.hps.recon.tracking.acts.SvtGeometryTestSupport.*;
import static org.junit.Assert.*;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

import org.hps.recon.tracking.acts.SvtGeometryExporter.Export;
import org.hps.recon.tracking.acts.SvtGeometryExporter.MaterialInfo;
import org.hps.recon.tracking.acts.SvtGeometryExporter.MaterialSlab;
import org.hps.recon.tracking.acts.SvtGeometryExporter.SensorGeometry;
import org.hps.recon.tracking.acts.SvtGeometryExporter.VolumeInfo;
import org.json.JSONArray;
import org.json.JSONObject;
import org.junit.BeforeClass;
import org.junit.Test;
import org.lcsim.geometry.Detector;

/**
 * Tests of the inputs needed for an ACTS Gen3 tracking geometry: sensor bounds, active
 * area, material, mother/passive volumes, and the z layout the Blueprint relies on.
 */
public class SvtGeometryMaterialTests {

    static Detector alignedDet;
    static Export aligned;
    static Export nominal;

    @BeforeClass
    public static void build() throws Exception {
        alignedDet = SvtTestDetectors.aligned();
        aligned = SvtGeometryExporter.extractAll(alignedDet);
        nominal = SvtGeometryExporter.extractAll(SvtTestDetectors.nominal());
    }

    /** Composing the volume placements along the path reproduces lcsim's sensor transform. */
    @Test
    public void composedPlacementsReproduceSensorTransform() {
        for (SensorGeometry g : aligned.sensors) {
            SvtGeometryExporter.Frame f = g.pathFrame;
            assertVec(label(g) + " translation", g.translation, f.t, 1e-9);
            assertVec(label(g) + " u", g.u, f.column(0), 1e-12);
            assertVec(label(g) + " v", g.v, f.column(1), 1e-12);
            assertVec(label(g) + " w", g.w, f.column(2), 1e-12);
        }
    }

    /** The SVT material in the lcsim geometry is the silicon of the sensors, one slab per sensor. */
    @Test
    public void sensorMaterialIsOneSiliconSlab() {
        for (SensorGeometry g : aligned.sensors) {
            assertEquals(label(g), "Silicon", g.sensorMaterial);
            assertEquals(label(g) + " number of material slabs", 1, g.slabs.size());
            MaterialSlab s = g.slabs.get(0);
            assertEquals(label(g), "Silicon", s.material);
            assertEquals(label(g) + " slab is the sensor volume", g.sensorVolume, s.volume);
            assertVec(label(g) + " slab = physical sensor box", g.center, s.center, 1e-12);
            assertEquals(label(g), 2 * g.halfLengths[2], s.thickness, 1e-12);
            assertEquals(label(g), g.halfLengths[0], s.halfU, 1e-12);
            assertEquals(label(g), g.halfLengths[1], s.halfV, 1e-12);
            assertEquals(label(g) + " thickness", g.thin ? 0.2 : 0.32, s.thickness, 1e-12);
            // same thickness as used by MaterialSupervisor (GBL/Kalman scattering)
            assertEquals(label(g) + " MaterialSupervisor thickness", g.thickness, s.thickness, 1e-12);
        }
    }

    @Test
    public void siliconMaterialProperties() {
        MaterialInfo si = aligned.materials.get("Silicon");
        assertNotNull("Silicon in material table", si);
        assertEquals("density g/cm3", 2.33, si.density, 1e-9);
        assertEquals("X0 mm (PDG 93.70)", 93.70, si.x0, 0.1);
        assertEquals("lambda_I mm (PDG 465.2)", 465.2, si.l0, 10.0);
        assertEquals("Z", 14.0, si.z, 1e-9);
        assertEquals("A", 28.0855, si.ar, 1e-3);
        for (SensorGeometry g : aligned.sensors) {
            assertEquals(label(g) + " thickness in X0 = t / X0", g.thickness / si.x0, g.thicknessX0, 1e-12);
        }
    }

    /** Physical bounds, active area and readout segmentation are consistent. */
    @Test
    public void sensorBoundsActiveAreaAndReadout() {
        for (SensorGeometry g : aligned.sensors) {
            String l = label(g);
            assertVec(l + " active centre", new double[] {0, 0, 0}, g.activeCenter, 0.0);
            assertEquals(l + " physical box centred in w", 0.0, g.center[2], 1e-12);
            for (int i = 0; i < 2; ++i) {
                assertTrue(l + " active area inside the sensor along " + "uv".charAt(i),
                        Math.abs(g.center[i]) + g.activeHalfLengths[i] <= g.halfLengths[i] + 1e-9);
            }
            if (g.thin) {
                assertVec(l + " thin sensor half lengths", new double[] {7.2625, 15.0, 0.1}, g.halfLengths, 1e-9);
                // 510 channels at 55 um cover twice the active width (two readout channels per strip position)
                assertEquals(l, 2 * g.activeHalfLengths[0], g.nReadoutStrips / 2 * g.readoutPitch, 1e-3);
            } else {
                assertVec(l + " thick sensor half lengths", new double[] {20.17, 50.0, 0.16}, g.halfLengths, 1e-9);
                // 639 channels at 60 um span the active width
                assertEquals(l, 2 * g.activeHalfLengths[0], g.nReadoutStrips * g.readoutPitch, 1e-3);
            }
        }
    }

    /** The mother chain is world / tracking region / SVT vacuum box, and the box holds every sensor. */
    @Test
    public void motherVolumesContainTheSensors() {
        List<String> names = new ArrayList<String>();
        for (VolumeInfo v : aligned.motherVolumes) names.add(v.name);
        assertEquals("[world, tracking_region, base]", names.toString());
        VolumeInfo box = aligned.motherVolumes.get(2);
        assertEquals("Vacuum", box.material);
        assertEquals("box", box.shape);
        for (SensorGeometry g : aligned.sensors) {
            for (double a : new double[] {-1, 1}) {
                for (double b : new double[] {-1, 1}) {
                    double[] corner = g.localToGlobal(new double[] {g.center[0] + a * g.halfLengths[0],
                            g.center[1] + b * g.halfLengths[1], 0});
                    assertTrue(label(g) + " corner inside SVT box", inside(box, corner));
                }
            }
        }
        assertEquals("tracking_region", aligned.passiveScope);
    }

    /**
     * No passive material inside the SVT box or upstream of the last sensor; in the tracking region
     * the only other material is the hodoscope (pixels, reflectors, covers, buffer) in front of the ECal.
     */
    @Test
    public void passiveMaterialIsOnlyTheHodoscopeDownstreamOfTheSvt() {
        VolumeInfo box = aligned.motherVolumes.get(2);
        double lastSensorZ = -1e9;
        for (SensorGeometry g : aligned.sensors) lastSensorZ = Math.max(lastSensorZ, g.translation[2] + 50);
        assertFalse("passive volumes found", aligned.passiveVolumes.isEmpty());
        for (VolumeInfo v : aligned.passiveVolumes) {
            assertFalse(v.name + " is inside the SVT box", inside(box, v.translation));
            assertEquals(v.name + " shape", "box", v.shape);
            double halfExtentZ = Math.abs(v.x[2]) * v.dimensions[0] + Math.abs(v.y[2]) * v.dimensions[1]
                    + Math.abs(v.z[2]) * v.dimensions[2];
            assertTrue(v.name + " is downstream of the SVT", v.translation[2] - halfExtentZ > lastSensorZ);
            assertTrue(v.name + ": unexpected passive volume (new material in the tracking region?)",
                    v.name.matches("(?i)(hodo|scint).*"));
            assertTrue(v.name + " material listed", aligned.materials.containsKey(v.material));
        }
    }

    /**
     * Gen3 layout assumption: the sensors of one (layer, half) occupy a z interval that does not
     * overlap any other (layer, half), so the SVT can be built as one CuboidContainer stacked along z.
     */
    @Test
    public void layerHalvesAreDisjointInZ() {
        for (Export e : new Export[] {nominal, aligned}) {
            Map<Double, double[]> intervals = new TreeMap<Double, double[]>();
            Map<String, double[]> byGroup = new TreeMap<String, double[]>();
            for (SensorGeometry g : e.sensors) {
                String key = String.format("L%02d%s", g.layer, g.top ? "t" : "b");
                double[] zr = byGroup.containsKey(key) ? byGroup.get(key) : new double[] {1e9, -1e9};
                for (double a : new double[] {-1, 1})
                    for (double b : new double[] {-1, 1})
                        for (double c : new double[] {-1, 1}) {
                            double z = g.localToGlobal(new double[] {g.center[0] + a * g.halfLengths[0],
                                    g.center[1] + b * g.halfLengths[1], c * g.halfLengths[2]})[2];
                            zr[0] = Math.min(zr[0], z);
                            zr[1] = Math.max(zr[1], z);
                        }
                byGroup.put(key, zr);
            }
            assertEquals("14 layers x 2 halves", 28, byGroup.size());
            for (double[] zr : byGroup.values()) intervals.put(zr[0], zr);
            double minGap = 1e9;
            double[] prev = null;
            for (double[] zr : intervals.values()) {
                if (prev != null) minGap = Math.min(minGap, zr[0] - prev[1]);
                prev = zr;
            }
            System.out.printf("%s: smallest z gap between layer halves %.3f mm%n", e.detector, minGap);
            assertTrue(e.detector + ": smallest z gap between layer halves " + minGap + " mm", minGap > 0.5);
        }
    }

    @Test
    public void jsonContainsTheGen3Inputs() throws Exception {
        JSONObject doc = parse(toJson(alignedDet));
        assertEquals(2, doc.getInt("format_version"));
        JSONObject si = doc.getJSONObject("materials").getJSONObject("Silicon");
        MaterialInfo m = aligned.materials.get("Silicon");
        assertEquals(m.x0, si.getDouble("x0"), 0.0);
        assertEquals(m.l0, si.getDouble("l0"), 0.0);
        assertEquals(m.density, si.getDouble("density"), 0.0);
        assertEquals(m.ar, si.getDouble("ar"), 0.0);
        assertEquals(m.z, si.getDouble("z"), 0.0);
        assertEquals(aligned.motherVolumes.size(), doc.getJSONArray("mother_volumes").length());
        assertEquals(aligned.passiveVolumes.size(), doc.getJSONArray("passive_volumes").length());
        JSONArray sensors = doc.getJSONArray("sensors");
        for (int i = 0; i < sensors.length(); ++i) {
            JSONObject s = sensors.getJSONObject(i);
            SensorGeometry g = aligned.sensors.get(i);
            assertVec("half_lengths", g.halfLengths, vec(s.getJSONArray("half_lengths")), 0.0);
            assertVec("center", g.center, vec(s.getJSONArray("center")), 0.0);
            JSONArray a = s.getJSONArray("active_half_lengths");
            assertEquals(g.activeHalfLengths[0], a.getDouble(0), 0.0);
            assertEquals(g.activeHalfLengths[1], a.getDouble(1), 0.0);
            assertVec("active_center", g.activeCenter, vec(s.getJSONArray("active_center")), 0.0);
            JSONArray slabs = s.getJSONArray("material_slabs");
            assertEquals(g.slabs.size(), slabs.length());
            JSONObject slab = slabs.getJSONObject(0);
            assertEquals(g.slabs.get(0).material, slab.getString("material"));
            assertEquals(g.slabs.get(0).thickness, slab.getDouble("thickness"), 0.0);
        }
    }

    /** Point inside a box volume (global coordinates). */
    static boolean inside(VolumeInfo box, double[] p) {
        double[] d = sub(p, box.translation);
        double[][] ax = {box.x, box.y, box.z};
        for (int i = 0; i < 3; ++i) {
            if (Math.abs(dot(d, ax[i])) > box.dimensions[i] + 1e-9) return false;
        }
        return true;
    }
}
