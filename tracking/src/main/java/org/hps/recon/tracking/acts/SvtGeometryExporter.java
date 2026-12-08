package org.hps.recon.tracking.acts;

import hep.physics.vec.Hep3Vector;

import java.io.IOException;
import java.io.Writer;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

import org.hps.recon.tracking.CoordinateTransformations;
import org.hps.recon.tracking.MaterialSupervisor;
import org.hps.recon.tracking.MaterialSupervisor.ScatteringDetectorVolume;
import org.hps.recon.tracking.MaterialSupervisor.SiStripPlane;
import org.lcsim.detector.ILogicalVolume;
import org.lcsim.detector.IPhysicalVolume;
import org.lcsim.detector.ITransform3D;
import org.lcsim.detector.material.IMaterial;
import org.lcsim.detector.solids.Box;
import org.lcsim.detector.solids.ISolid;
import org.lcsim.detector.solids.Tube;
import org.lcsim.detector.tracker.silicon.HpsSiSensor;
import org.lcsim.detector.tracker.silicon.HpsThinSiSensor;
import org.lcsim.geometry.Detector;

/**
 * Extracts the SVT geometry and material from an lcsim {@link Detector} and
 * serialises it to JSON, as input for building an ACTS (Gen3 / Blueprint)
 * tracking geometry in the C++ port.
 *
 * <p>Per sensor it records:
 * <ul>
 * <li>the sensor local-to-global transform used by the Kalman tracking and by
 * {@code SiTrackerHitStrip1D.getTransformedHit(SENSOR)}: rotation columns u, v, w
 * (u = measured coordinate, v = along the strip, w = normal) and the translation,
 * detector frame, mm, {@code global = R * local + translation}. In ACTS this is the
 * PlaneSurface transform (local x = u, local y = v);</li>
 * <li>the physical silicon bounds (sensor volume box) and the active area (active
 * sensor daughter volume), in the sensor frame;</li>
 * <li>the material stack of the half-module: every top-most non-vacuum volume of the
 * half-module tree, with its material, thickness along w and placement in the sensor
 * frame;</li>
 * <li>identifiers (sensor id, layer, module, millepede id) and readout parameters.</li>
 * </ul>
 * It also records the material table, the mother volumes of the sensors (world,
 * tracking region, SVT vacuum box) and every other non-vacuum volume inside the
 * tracking region ("passive volumes", e.g. the hodoscope), so the C++ side can
 * decide what to include.
 *
 * <p>This class has no lcsim {@code Driver} dependencies, so it can be unit
 * tested on a {@link Detector} built directly from a compact description.
 */
public final class SvtGeometryExporter {

    /**
     * Bump when the JSON layout changes. 2: adds materials, sensor bounds and active area,
     * material slabs, mother and passive volumes.
     */
    public static final int FORMAT_VERSION = 2;

    /** System property that makes lcsim read the SVT alignment from the conditions database. */
    public static final String DB_ALIGNMENT_PROPERTY = "org.hps.conditions.enableSvtAlignmentConstants";

    /** Materials below this density (g/cm3) are treated as vacuum (lcsim "Vacuum", "TrackingMaterial"). */
    public static final double VACUUM_DENSITY = 1e-4;

    private SvtGeometryExporter() {
    }

    // ------------------------------------------------------------------ frames

    /** Rigid placement: global = r * local + t; the columns of r are the local axes. */
    public static final class Frame {
        public final double[][] r;
        public final double[] t;

        Frame(double[][] r, double[] t) {
            this.r = r;
            this.t = t;
        }

        static Frame identity() {
            return new Frame(new double[][] {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, new double[] {0, 0, 0});
        }

        /** Frame of an lcsim transform that maps local to mother coordinates. */
        static Frame of(ITransform3D tr) {
            double[][] r = new double[3][3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    r[i][j] = tr.getRotation().getRotationMatrix().e(i, j);
            return new Frame(r, tr.getTranslation().getTranslationVector().v().clone());
        }

        /** this o child: maps child-local coordinates to the frame this is expressed in. */
        Frame compose(Frame child) {
            double[][] r2 = new double[3][3];
            double[] t2 = t.clone();
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    double s = 0;
                    for (int k = 0; k < 3; ++k) s += r[i][k] * child.r[k][j];
                    r2[i][j] = s;
                }
                for (int k = 0; k < 3; ++k) t2[i] += r[i][k] * child.t[k];
            }
            return new Frame(r2, t2);
        }

        Frame inverse() {
            double[][] rt = new double[3][3];
            double[] ti = new double[3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    rt[i][j] = r[j][i];
            for (int i = 0; i < 3; ++i)
                for (int k = 0; k < 3; ++k)
                    ti[i] -= rt[i][k] * t[k];
            return new Frame(rt, ti);
        }

        double[] column(int j) {
            return new double[] {r[0][j], r[1][j], r[2][j]};
        }
    }

    /** Global frame of the leaf of a world-to-leaf path of physical volumes. */
    static Frame globalFrame(List<IPhysicalVolume> path) {
        Frame f = Frame.identity();
        for (int i = 1; i < path.size(); ++i) f = f.compose(Frame.of(path.get(i).getTransform()));
        return f;
    }

    // ------------------------------------------------------------------ data

    /** Material properties as needed by Acts::Material::fromMassDensity. */
    public static final class MaterialInfo {
        public String name;
        /** g/cm3 */
        public double density;
        /** radiation length, mm */
        public double x0;
        /** nuclear interaction length, mm */
        public double l0;
        /** effective A (g/mol) and Z */
        public double ar;
        public double z;

        static MaterialInfo of(IMaterial m) {
            MaterialInfo i = new MaterialInfo();
            i.name = m.getName();
            i.density = m.getDensity();
            i.x0 = 10.0 * m.getRadiationLength() / m.getDensity();
            i.l0 = 10.0 * m.getNuclearInteractionLength() / m.getDensity();
            i.ar = m.getA();
            i.z = m.getZ();
            return i;
        }
    }

    /** One homogeneous layer of a sensor's half-module, in the sensor frame. */
    public static final class MaterialSlab {
        public String volume;
        public String material;
        /** full extent along w (mm) */
        public double thickness;
        /** box centre in the sensor frame (u, v, w) */
        public double[] center;
        /** half lengths along u and v */
        public double halfU;
        public double halfV;
    }

    /** A volume outside the sensors (mother or passive), in the global frame. */
    public static final class VolumeInfo {
        public String name;
        public String material;
        /** "box", "tube" or the lcsim solid class name if not supported */
        public String shape;
        /** box: half x, y, z; tube: rmin, rmax, half z; otherwise empty */
        public double[] dimensions;
        public double[] translation;
        /** rotation columns: local x, y, z axes in the global frame */
        public double[] x;
        public double[] y;
        public double[] z;
        /** number of daughter volumes (passive volumes are not descended into) */
        public int nDaughters;

        static VolumeInfo of(IPhysicalVolume pv, Frame global) {
            VolumeInfo v = new VolumeInfo();
            ILogicalVolume lv = pv.getLogicalVolume();
            v.name = pv.getName();
            v.material = lv.getMaterial().getName();
            ISolid s = lv.getSolid();
            if (s instanceof Box) {
                Box b = (Box) s;
                v.shape = "box";
                v.dimensions = new double[] {b.getXHalfLength(), b.getYHalfLength(), b.getZHalfLength()};
            } else if (s instanceof Tube) {
                Tube t = (Tube) s;
                v.shape = "tube";
                v.dimensions = new double[] {t.getInnerRadius(), t.getOuterRadius(), t.getZHalfLength()};
            } else {
                v.shape = s.getClass().getSimpleName();
                v.dimensions = new double[0];
            }
            v.translation = global.t.clone();
            v.x = global.column(0);
            v.y = global.column(1);
            v.z = global.column(2);
            v.nDaughters = lv.getDaughters().size();
            return v;
        }
    }

    /** Geometry of one sensor plane, as exported. */
    public static final class SensorGeometry {
        public String name;
        public long sensorId;
        public int layer;
        public int module;
        public int millepedeId;
        public boolean top;
        public boolean axial;
        public String side;
        public boolean thin;
        public double[] translation;
        public double[] u;
        public double[] v;
        public double[] w;
        /** lcsim sensor volume */
        public String sensorVolume;
        public String sensorMaterial;
        /** half lengths of the physical sensor (silicon) box along u, v, w, and its centre in the sensor frame */
        public double[] halfLengths;
        public double[] center;
        /**
         * active area: half lengths along u, v and centre (u, v, w) in the sensor frame. The sensor frame
         * is the frame of the active-area volume, so the centre is (0, 0, 0).
         */
        public double[] activeHalfLengths;
        public double[] activeCenter;
        /** material stack of the half-module (sensor frame) */
        public List<MaterialSlab> slabs = new ArrayList<MaterialSlab>();
        /**
         * MaterialSupervisor.SiStripPlane quantities, converted to the detector frame. planeOrigin is
         * NOT exported: SiStripPlane.setOrigin() applies the p-side offset in the wrong frame (it ends up
         * along global y instead of along the normal; KalmanInterface calls it the "old, bad point").
         * width/length and measured/unmeasured dimension are those of the half-module box, not of the
         * sensor; use halfLengths for the sensor.
         */
        public double[] planeOrigin;
        public double[] planeNormal;
        public double[] planeMeasuredDir;
        public double[] planeUnmeasuredDir;
        public double width;
        public double length;
        public double measuredDimension;
        public double unmeasuredDimension;
        public double thickness;
        public double thicknessX0;
        public double readoutPitch;
        public double sensePitch;
        public int nReadoutStrips;
        /** The underlying sensor (not exported; for cross-checks). */
        public transient HpsSiSensor sensor;
        /** Global frame obtained by composing the volume placements along the path (cross-check). */
        public transient Frame pathFrame;

        static SensorGeometry from(SiStripPlane plane) {
            SensorGeometry g = new SensorGeometry();
            HpsSiSensor s = (HpsSiSensor) plane.getSensor();
            ITransform3D l2g = s.getGeometry().getLocalToGlobal();
            g.sensor = s;
            g.name = s.getName();
            g.sensorId = s.getIdentifier().getValue();
            g.layer = s.getLayerNumber();
            g.module = s.getModuleNumber();
            g.millepedeId = s.getMillepedeId();
            g.top = s.isTopLayer();
            g.axial = s.isAxial();
            g.side = s.getSide();
            g.thin = s instanceof HpsThinSiSensor;
            g.translation = l2g.getTranslation().getTranslationVector().v().clone();
            g.u = new double[3];
            g.v = new double[3];
            g.w = new double[3];
            for (int row = 0; row < 3; ++row) {
                g.u[row] = l2g.getRotation().getRotationMatrix().e(row, 0);
                g.v[row] = l2g.getRotation().getRotationMatrix().e(row, 1);
                g.w[row] = l2g.getRotation().getRotationMatrix().e(row, 2);
            }
            // SiStripPlane works in the hps *tracking* frame; convert to the detector frame
            g.planeOrigin = toDetector(plane.origin());
            g.planeNormal = toDetector(plane.normal());
            g.planeMeasuredDir = toDetector(plane.getMeasuredCoordinate());
            g.planeUnmeasuredDir = toDetector(plane.getUnmeasuredCoordinate());
            g.width = plane.getWidth();
            g.length = plane.getLength();
            g.measuredDimension = plane.getMeasuredDimension();
            g.unmeasuredDimension = plane.getUnmeasuredDimension();
            g.thickness = plane.getThickness();
            g.thicknessX0 = plane.getThicknessInRL();
            g.readoutPitch = s.getReadoutStripPitch();
            g.sensePitch = s.getSenseStripPitch();
            g.nReadoutStrips = s.getNumberOfChannels();
            g.fillVolumes(s);
            return g;
        }

        /**
         * Bounds, active area and material stack from the lcsim volume tree. The sensor detector
         * element is the active-area volume; its mother is the physical silicon box, whose mother
         * is the half-module.
         */
        private void fillVolumes(HpsSiSensor s) {
            List<IPhysicalVolume> path = pathOf(s);
            int n = path.size();
            IPhysicalVolume activePv = path.get(n - 1);
            IPhysicalVolume sensorPv = path.get(n - 2);
            ILogicalVolume sensorLv = sensorPv.getLogicalVolume();
            pathFrame = globalFrame(path);
            Frame toSensorFrame = pathFrame.inverse();

            // active area = the detector element volume, centred on the sensor frame by construction
            Box active = asBox(activePv.getLogicalVolume(), "active sensor");
            activeHalfLengths = new double[] {active.getXHalfLength(), active.getYHalfLength()};
            activeCenter = new double[] {0, 0, 0};
            if (sensorLv.getDaughters().size() != 1 || sensorLv.getDaughters().get(0) != activePv) {
                throw new IllegalStateException(sensorPv.getName() + ": expected the active area as only daughter");
            }

            // physical silicon box
            sensorVolume = sensorPv.getName();
            sensorMaterial = sensorLv.getMaterial().getName();
            Frame sensorBoxInSensor = toSensorFrame.compose(globalFrame(path.subList(0, n - 1)));
            requireAligned(sensorBoxInSensor, sensorVolume);
            Box box = asBox(sensorLv, "sensor");
            halfLengths = new double[] {box.getXHalfLength(), box.getYHalfLength(), box.getZHalfLength()};
            center = sensorBoxInSensor.t.clone();

            // material stack: top-most non-vacuum volumes of the half-module
            Frame moduleInSensor = toSensorFrame.compose(globalFrame(path.subList(0, n - 2)));
            collectSlabs(path.get(n - 3).getLogicalVolume(), moduleInSensor);
            if (slabs.isEmpty()) throw new IllegalStateException(sensorVolume + ": no material found in half-module");
        }

        private void collectSlabs(ILogicalVolume mother, Frame motherInSensor) {
            for (IPhysicalVolume d : mother.getDaughters()) {
                Frame f = motherInSensor.compose(Frame.of(d.getTransform()));
                ILogicalVolume lv = d.getLogicalVolume();
                if (lv.getMaterial().getDensity() < VACUUM_DENSITY) {
                    collectSlabs(lv, f);
                    continue;
                }
                requireAligned(f, d.getName());
                Box b = asBox(lv, "half-module component");
                requireSameMaterialBelow(lv, lv.getMaterial().getName(), d.getName());
                MaterialSlab slab = new MaterialSlab();
                slab.volume = d.getName();
                slab.material = lv.getMaterial().getName();
                slab.thickness = 2 * b.getZHalfLength();
                slab.center = f.t.clone();
                slab.halfU = b.getXHalfLength();
                slab.halfV = b.getYHalfLength();
                slabs.add(slab);
            }
        }

        /** global = R * local + translation */
        public double[] localToGlobal(double[] local) {
            double[] out = translation.clone();
            for (int i = 0; i < 3; ++i) {
                out[i] += u[i] * local[0] + v[i] * local[1] + w[i] * local[2];
            }
            return out;
        }

        /** local = R^T * (global - translation) */
        public double[] globalToLocal(double[] global) {
            double[] d = {global[0] - translation[0], global[1] - translation[1], global[2] - translation[2]};
            return new double[] {dot(u, d), dot(v, d), dot(w, d)};
        }
    }

    /** World-to-sensor path of physical volumes. */
    static List<IPhysicalVolume> pathOf(HpsSiSensor s) {
        List<IPhysicalVolume> path = new ArrayList<IPhysicalVolume>();
        for (IPhysicalVolume pv : s.getGeometry().getPath()) path.add(pv);
        return path;
    }

    static Box asBox(ILogicalVolume lv, String what) {
        if (!(lv.getSolid() instanceof Box)) {
            throw new IllegalStateException(what + " " + lv.getName() + " is a " + lv.getSolid().getClass().getSimpleName()
                    + ", only boxes are supported");
        }
        return (Box) lv.getSolid();
    }

    /** Components of the material stack must be parallel to the sensor (rotation = identity). */
    static void requireAligned(Frame f, String name) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                if (Math.abs(f.r[i][j] - (i == j ? 1 : 0)) > 1e-9) {
                    throw new IllegalStateException(name + " is rotated with respect to its sensor; not supported");
                }
    }

    /** A material slab is described by one material; daughters of another material would be lost. */
    static void requireSameMaterialBelow(ILogicalVolume lv, String material, String name) {
        for (IPhysicalVolume d : lv.getDaughters()) {
            if (!d.getLogicalVolume().getMaterial().getName().equals(material)) {
                throw new IllegalStateException(name + " contains " + d.getName() + " of a different material ("
                        + d.getLogicalVolume().getMaterial().getName() + "); not supported");
            }
            requireSameMaterialBelow(d.getLogicalVolume(), material, name);
        }
    }

    static double[] toDetector(Hep3Vector trackingFrameVector) {
        return CoordinateTransformations.transformVectorToDetector(trackingFrameVector).v().clone();
    }

    static double dot(double[] a, double[] b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    /** Where the alignment constants come from, given the current system properties. */
    public static String alignmentSource() {
        return System.getProperty(DB_ALIGNMENT_PROPERTY) != null ? "database" : "compact";
    }

    // ------------------------------------------------------------------ extraction

    /** Everything that is written to the JSON file. */
    public static final class Export {
        public String detector;
        public String alignmentSource;
        public List<SensorGeometry> sensors;
        public Map<String, MaterialInfo> materials = new LinkedHashMap<String, MaterialInfo>();
        /** world ... SVT box: the common mother chain of the sensor half-modules */
        public List<VolumeInfo> motherVolumes = new ArrayList<VolumeInfo>();
        /** non-vacuum volumes inside the tracking region that are not part of a sensor half-module */
        public List<VolumeInfo> passiveVolumes = new ArrayList<VolumeInfo>();
        /** name of the volume searched for passive material (child of the world containing the SVT) */
        public String passiveScope;
    }

    /** One entry per SVT sensor, sorted by (layer, module). */
    public static List<SensorGeometry> extract(Detector det) {
        MaterialSupervisor materialManager = new MaterialSupervisor();
        materialManager.buildModel(det);
        List<SensorGeometry> out = new ArrayList<SensorGeometry>();
        for (ScatteringDetectorVolume vol : materialManager.getMaterialVolumes()) {
            out.add(SensorGeometry.from((SiStripPlane) vol));
        }
        Collections.sort(out, Comparator.comparingInt((SensorGeometry g) -> g.layer)
                .thenComparingInt(g -> g.module));
        return out;
    }

    /** Sensors, materials, mother and passive volumes. */
    public static Export extractAll(Detector det) {
        Export e = new Export();
        e.detector = det.getDetectorName();
        e.alignmentSource = alignmentSource();
        e.sensors = extract(det);

        // common mother chain (world, ...) of all half-modules
        List<IPhysicalVolume> common = null;
        Set<IPhysicalVolume> halfModules = Collections.newSetFromMap(new IdentityHashMap<IPhysicalVolume, Boolean>());
        for (SensorGeometry g : e.sensors) {
            List<IPhysicalVolume> path = pathOf(g.sensor);
            // path: ..., half-module, physical sensor, active sensor (the detector element)
            List<IPhysicalVolume> mothers = path.subList(0, path.size() - 3);
            halfModules.add(path.get(path.size() - 3));
            if (common == null) {
                common = new ArrayList<IPhysicalVolume>(mothers);
            } else {
                int n = 0;
                while (n < common.size() && n < mothers.size() && common.get(n) == mothers.get(n)) ++n;
                common = new ArrayList<IPhysicalVolume>(common.subList(0, n));
            }
        }
        if (common == null || common.isEmpty()) throw new IllegalStateException("no common mother volume for the sensors");
        for (int i = 0; i < common.size(); ++i) {
            e.motherVolumes.add(VolumeInfo.of(common.get(i), globalFrame(common.subList(0, i + 1))));
            addMaterial(e, common.get(i).getLogicalVolume().getMaterial());
        }
        for (SensorGeometry g : e.sensors) {
            for (IPhysicalVolume pv : pathOf(g.sensor)) addMaterial(e, pv.getLogicalVolume().getMaterial());
        }

        // passive material inside the child of the world that contains the SVT
        if (common.size() >= 2) {
            IPhysicalVolume scope = common.get(1);
            e.passiveScope = scope.getName();
            Set<IPhysicalVolume> mothers = Collections.newSetFromMap(new IdentityHashMap<IPhysicalVolume, Boolean>());
            mothers.addAll(common);
            collectPassive(e, scope.getLogicalVolume(), globalFrame(common.subList(0, 2)), mothers, halfModules);
        }
        return e;
    }

    private static void addMaterial(Export e, IMaterial m) {
        if (!e.materials.containsKey(m.getName())) e.materials.put(m.getName(), MaterialInfo.of(m));
    }

    private static void collectPassive(Export e, ILogicalVolume mother, Frame motherGlobal, Set<IPhysicalVolume> mothers,
            Set<IPhysicalVolume> halfModules) {
        for (IPhysicalVolume d : mother.getDaughters()) {
            if (halfModules.contains(d)) continue;
            Frame f = motherGlobal.compose(Frame.of(d.getTransform()));
            IMaterial m = d.getLogicalVolume().getMaterial();
            if (mothers.contains(d) || m.getDensity() < VACUUM_DENSITY) {
                collectPassive(e, d.getLogicalVolume(), f, mothers, halfModules);
            } else {
                e.passiveVolumes.add(VolumeInfo.of(d, f));
                addMaterial(e, m);
            }
        }
    }

    // ------------------------------------------------------------------ JSON

    /** Full-precision JSON number (round-trips exactly through Double.parseDouble). */
    static String num(double d) {
        if (Double.isNaN(d) || Double.isInfinite(d)) {
            throw new IllegalArgumentException("non-finite value cannot be written to JSON: " + d);
        }
        return Double.toString(d);
    }

    static String vec(double[] v) {
        StringBuilder sb = new StringBuilder("[");
        for (int i = 0; i < v.length; ++i) sb.append(i > 0 ? ", " : "").append(num(v[i]));
        return sb.append("]").toString();
    }

    static String vec(Hep3Vector v) {
        return vec(v.v());
    }

    static String str(String s) {
        StringBuilder sb = new StringBuilder("\"");
        for (char c : s.toCharArray()) {
            if (c == '"' || c == '\\') sb.append('\\');
            sb.append(c);
        }
        return sb.append('"').toString();
    }

    /** Minimal ordered JSON object builder (one key per line). */
    static final class Obj {
        private final StringBuilder sb = new StringBuilder();
        private final String indent;
        private boolean first = true;

        Obj(String indent) {
            this.indent = indent;
        }

        Obj put(String key, String rawValue) {
            sb.append(first ? "" : ",\n").append(indent).append("  ").append(str(key)).append(": ").append(rawValue);
            first = false;
            return this;
        }

        String build() {
            return first ? "{}" : "{\n" + sb + "\n" + indent + "}";
        }
    }

    static String array(List<String> items, String indent) {
        if (items.isEmpty()) return "[]";
        StringBuilder sb = new StringBuilder("[\n");
        for (int i = 0; i < items.size(); ++i) {
            sb.append(indent).append("  ").append(items.get(i)).append(i + 1 < items.size() ? ",\n" : "\n");
        }
        return sb.append(indent).append("]").toString();
    }

    static String materialJson(MaterialInfo m, String indent) {
        return new Obj(indent).put("density", num(m.density)).put("x0", num(m.x0)).put("l0", num(m.l0))
                .put("ar", num(m.ar)).put("z", num(m.z)).build();
    }

    static String volumeJson(VolumeInfo v, String indent) {
        return new Obj(indent).put("name", str(v.name)).put("material", str(v.material)).put("shape", str(v.shape))
                .put("dimensions", vec(v.dimensions)).put("translation", vec(v.translation)).put("x", vec(v.x))
                .put("y", vec(v.y)).put("z", vec(v.z)).put("n_daughters", Integer.toString(v.nDaughters)).build();
    }

    static String sensorJson(SensorGeometry g, String indent) {
        String in2 = indent + "  ";
        List<String> slabs = new ArrayList<String>();
        for (MaterialSlab s : g.slabs) {
            slabs.add(new Obj(in2 + "  ").put("volume", str(s.volume)).put("material", str(s.material))
                    .put("thickness", num(s.thickness)).put("center", vec(s.center)).put("half_u", num(s.halfU))
                    .put("half_v", num(s.halfV)).build());
        }
        return new Obj(indent)
                .put("name", str(g.name))
                .put("sensor_id", Long.toString(g.sensorId))
                .put("layer", Integer.toString(g.layer))
                .put("module", Integer.toString(g.module))
                .put("millepede_id", Integer.toString(g.millepedeId))
                .put("top", Boolean.toString(g.top))
                .put("axial", Boolean.toString(g.axial))
                .put("side", str(g.side))
                .put("thin", Boolean.toString(g.thin))
                .put("translation", vec(g.translation))
                .put("u", vec(g.u))
                .put("v", vec(g.v))
                .put("w", vec(g.w))
                .put("sensor_volume", str(g.sensorVolume))
                .put("sensor_material", str(g.sensorMaterial))
                .put("half_lengths", vec(g.halfLengths))
                .put("center", vec(g.center))
                .put("active_half_lengths", vec(g.activeHalfLengths))
                .put("active_center", vec(g.activeCenter))
                .put("material_slabs", array(slabs, in2))
                .put("plane_normal", vec(g.planeNormal))
                .put("plane_measured_dir", vec(g.planeMeasuredDir))
                .put("plane_unmeasured_dir", vec(g.planeUnmeasuredDir))
                .put("width", num(g.width))
                .put("length", num(g.length))
                .put("measured_dimension", num(g.measuredDimension))
                .put("unmeasured_dimension", num(g.unmeasuredDimension))
                .put("thickness", num(g.thickness))
                .put("thickness_x0", num(g.thicknessX0))
                .put("readout_pitch", num(g.readoutPitch))
                .put("sense_pitch", num(g.sensePitch))
                .put("n_readout_strips", Integer.toString(g.nReadoutStrips))
                .build();
    }

    /** Writes the JSON document. */
    public static void writeJson(Export e, Writer out) throws IOException {
        String in1 = "  ";
        Obj mats = new Obj(in1);
        for (MaterialInfo m : e.materials.values()) mats.put(m.name, materialJson(m, in1 + "  "));
        List<String> mothers = new ArrayList<String>();
        for (VolumeInfo v : e.motherVolumes) mothers.add(volumeJson(v, in1 + "  "));
        List<String> passive = new ArrayList<String>();
        for (VolumeInfo v : e.passiveVolumes) passive.add(volumeJson(v, in1 + "  "));
        List<String> sensors = new ArrayList<String>();
        for (SensorGeometry g : e.sensors) sensors.add(sensorJson(g, in1 + "  "));
        String doc = new Obj("")
                .put("format_version", Integer.toString(FORMAT_VERSION))
                .put("detector", str(e.detector))
                .put("alignment_source", str(e.alignmentSource))
                .put("units", new Obj(in1).put("length", str("mm")).put("density", str("g/cm3"))
                        .put("ar", str("g/mol")).build())
                .put("frame", str("HPS detector/global frame (z ~ beam, y up)"))
                .put("convention", str("sensor rotation columns u,v,w = sensor local axes in the global frame; "
                        + "u = measured coordinate (ACTS loc0), v = along strip (loc1), w = normal; "
                        + "global = R*local + translation; the sensor frame is the active-area frame; half_lengths/center "
                        + "(physical silicon box), active_* and material_slabs are in the sensor frame; volumes: x,y,z = local axes in the global frame, box dimensions = half "
                        + "lengths, tube dimensions = rmin, rmax, half z; materials: x0 and l0 in mm"))
                .put("materials", mats.build())
                .put("mother_volumes", array(mothers, in1))
                .put("passive_scope", e.passiveScope == null ? "null" : str(e.passiveScope))
                .put("passive_volumes", array(passive, in1))
                .put("sensors", array(sensors, in1))
                .build();
        out.write(doc);
        out.write("\n");
        out.flush();
    }

    /** Convenience: extract and write. */
    public static Export export(Detector det, Writer out) throws IOException {
        Export e = extractAll(det);
        writeJson(e, out);
        return e;
    }

    /** Format helper shared with the driver for the per-hit output. */
    static String fmt(String format, Object... args) {
        return String.format(Locale.ROOT, format, args);
    }
}
