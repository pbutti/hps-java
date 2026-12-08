package org.hps.recon.tracking.acts;

import hep.physics.matrix.SymmetricMatrix;
import hep.physics.vec.BasicHep3Vector;

import java.io.FileWriter;
import java.io.IOException;
import java.io.PrintWriter;
import java.io.Writer;
import java.util.List;

import org.lcsim.detector.tracker.silicon.HpsSiSensor;
import org.lcsim.event.EventHeader;
import org.lcsim.event.RawTrackerHit;
import org.lcsim.event.TrackerHit;
import org.lcsim.geometry.Detector;
import org.lcsim.geometry.FieldMap;
import org.lcsim.recon.tracking.digitization.sisim.SiTrackerHitStrip1D;
import org.lcsim.recon.tracking.digitization.sisim.TrackerHitType;
import org.lcsim.util.Driver;

/**
 * Exports the SVT geometry (see {@link SvtGeometryExporter}) for the C++/ACTS
 * tracking port when the detector is set up.
 *
 * <p>Optional outputs: field-map samples along the beam line and on a coarse grid
 * ({@code fieldOutputFile}); and, for the first {@code nHitEvents} events,
 * every strip cluster in global and sensor-local coordinates
 * ({@code hitOutputFile}, JSON Lines), as a reference for the C++ measurement
 * conversion.
 */
public class SvtGeometryExportDriver extends Driver {

    private String outputFile = "svt_geometry.json";
    private String fieldOutputFile = null;
    private String hitOutputFile = null;
    private String stripHitCollectionName = "StripClusterer_SiTrackerHitStrip1D";
    private int nHitEvents = 100;

    private PrintWriter hitWriter = null;
    private int nHitEventsWritten = 0;
    private List<SvtGeometryExporter.SensorGeometry> lastExport = null;

    public void setOutputFile(String s) { outputFile = s; }
    public void setFieldOutputFile(String s) { fieldOutputFile = s; }
    public void setHitOutputFile(String s) { hitOutputFile = s; }
    public void setStripHitCollectionName(String s) { stripHitCollectionName = s; }
    public void setNHitEvents(int n) { nHitEvents = n; }

    /** Sensors written by the last detectorChanged call (for tests). */
    List<SvtGeometryExporter.SensorGeometry> getLastExport() { return lastExport; }

    int getNHitEventsWritten() { return nHitEventsWritten; }

    @Override
    protected void detectorChanged(Detector det) {
        try (Writer out = new FileWriter(outputFile)) {
            lastExport = SvtGeometryExporter.export(det, out).sensors;
        } catch (IOException e) {
            throw new RuntimeException("cannot write " + outputFile, e);
        }
        System.out.printf("SvtGeometryExportDriver: wrote %d sensors of %s (alignment from %s) to %s%n",
                lastExport.size(), det.getDetectorName(), SvtGeometryExporter.alignmentSource(), outputFile);

        if (fieldOutputFile != null) {
            try (Writer out = new FileWriter(fieldOutputFile)) {
                writeFieldSamples(det.getFieldMap(), out);
            } catch (IOException e) {
                throw new RuntimeException("cannot write " + fieldOutputFile, e);
            }
            System.out.printf("SvtGeometryExportDriver: wrote field samples to %s%n", fieldOutputFile);
        }
        if (hitOutputFile != null && hitWriter == null) {
            try {
                hitWriter = new PrintWriter(new FileWriter(hitOutputFile));
            } catch (IOException e) {
                throw new RuntimeException("cannot open " + hitOutputFile, e);
            }
        }
    }

    /** Points (mm, detector frame) at which the field is sampled. */
    static double[][] fieldSamplePoints() {
        java.util.List<double[]> pts = new java.util.ArrayList<double[]>();
        for (double z = -600.; z <= 1500.; z += 10.) {
            pts.add(new double[] {0., 0., z});
        }
        // off-grid, off-axis points (offsets avoid the 5 mm map nodes)
        for (double x = -200.; x <= 250.; x += 50.) {
            for (double y = -60.; y <= 60.; y += 30.) {
                for (double z = -100.; z <= 1100.; z += 100.) {
                    pts.add(new double[] {x + 3.3, y + 1.7, z + 2.9});
                }
            }
        }
        return pts.toArray(new double[0][]);
    }

    /** Field (Tesla) at {@link #fieldSamplePoints()}, one "x y z Bx By Bz" line per point. */
    static void writeFieldSamples(FieldMap fm, Writer out) throws IOException {
        out.write("# x_mm y_mm z_mm Bx_T By_T Bz_T  (detector frame, lcsim FieldMap.getField)\n");
        for (double[] p : fieldSamplePoints()) {
            double[] b = fm.getField(new BasicHep3Vector(p[0], p[1], p[2])).v();
            out.write(SvtGeometryExporter.fmt("%.3f %.3f %.3f %.9g %.9g %.9g%n", p[0], p[1], p[2], b[0], b[1],
                    b[2]));
        }
        out.flush();
    }

    /** JSON object for one strip cluster: global and sensor-local position (same transform as Kalman). */
    static String hitToJson(TrackerHit hit, int index) {
        RawTrackerHit raw = (RawTrackerHit) hit.getRawHits().get(0);
        HpsSiSensor sensor = (HpsSiSensor) raw.getDetectorElement();
        SiTrackerHitStrip1D local = new SiTrackerHitStrip1D(hit)
                .getTransformedHit(TrackerHitType.CoordinateSystem.SENSOR);
        SymmetricMatrix lcov = local.getCovarianceAsMatrix();
        return "{\"index\": " + index + ", \"cell_id\": " + raw.getCellID() + ", \"sensor\": "
                + SvtGeometryExporter.str(sensor.getName()) + ", \"layer\": " + sensor.getLayerNumber()
                + ", \"module\": " + sensor.getModuleNumber() + ", \"global\": "
                + SvtGeometryExporter.vec(hit.getPosition()) + ", \"local\": "
                + SvtGeometryExporter.vec(local.getPosition()) + ", \"local_cov_uu\": "
                + SvtGeometryExporter.num(lcov.e(0, 0)) + ", \"time\": " + SvtGeometryExporter.num(hit.getTime())
                + ", \"nstrips\": " + hit.getRawHits().size() + "}";
    }

    @Override
    protected void process(EventHeader event) {
        if (hitWriter == null || nHitEventsWritten >= nHitEvents) return;
        if (!event.hasCollection(TrackerHit.class, stripHitCollectionName)) return;
        List<TrackerHit> hits = event.get(TrackerHit.class, stripHitCollectionName);
        StringBuilder sb = new StringBuilder();
        sb.append("{\"event\": ").append(event.getEventNumber()).append(", \"hits\": [");
        for (int i = 0; i < hits.size(); ++i) {
            if (i > 0) sb.append(", ");
            sb.append(hitToJson(hits.get(i), i));
        }
        sb.append("]}");
        hitWriter.println(sb);
        ++nHitEventsWritten;
    }

    @Override
    protected void endOfData() {
        if (hitWriter != null) {
            hitWriter.close();
            hitWriter = null;
            System.out.printf("SvtGeometryExportDriver: wrote hits of %d events to %s%n", nHitEventsWritten,
                    hitOutputFile);
        }
    }
}
