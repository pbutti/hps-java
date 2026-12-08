package org.hps.recon.tracking.acts;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.AtomicInteger;

import org.jdom.Document;
import org.jdom.Element;
import org.jdom.input.SAXBuilder;
import org.jdom.output.XMLOutputter;
import org.lcsim.geometry.Detector;
import org.lcsim.geometry.GeometryReader;

/**
 * Builds lcsim {@link Detector}s for tests directly from the compact XML
 * shipped in hps-detector-data, without the conditions database or network.
 *
 * <p>The compact document can be edited before building, e.g. to set all
 * millepede constants to zero (nominal geometry) or to perturb one alignment
 * parameter. The field map is removed (it would be downloaded and is not
 * needed for the SVT geometry).
 */
final class SvtTestDetectors {

    /** 2021 detector used as the reference in the tests. */
    static final String DETECTOR = "HPS_Run2021Pass2FEE";

    private static final AtomicInteger COUNTER = new AtomicInteger();

    private SvtTestDetectors() {
    }

    /** Parse {@code /<name>/compact.xml} from the classpath (hps-detector-data). */
    static Document compact(String name) throws Exception {
        String res = "/" + name + "/compact.xml";
        try (InputStream in = SvtTestDetectors.class.getResourceAsStream(res)) {
            if (in == null) throw new IllegalStateException("compact not found on classpath: " + res);
            return new SAXBuilder().build(in);
        }
    }

    static Element tracker(Document doc) {
        for (Object o : doc.getRootElement().getChild("detectors").getChildren("detector")) {
            Element e = (Element) o;
            if ("Tracker".equals(e.getAttributeValue("name"))) return e;
        }
        throw new IllegalStateException("no Tracker detector in compact");
    }

    static List<Element> constantElements(Document doc) {
        List<Element> out = new ArrayList<Element>();
        Element mc = tracker(doc).getChild("millepede_constants");
        if (mc == null) throw new IllegalStateException("no millepede_constants in Tracker");
        for (Object o : mc.getChildren("millepede_constant")) out.add((Element) o);
        return out;
    }

    /** id -> value expression (as written in the compact). */
    static Map<Integer, String> constants(Document doc) {
        Map<Integer, String> m = new LinkedHashMap<Integer, String>();
        for (Element e : constantElements(doc)) {
            m.put(Integer.valueOf(e.getAttributeValue("name")), e.getAttributeValue("value"));
        }
        return m;
    }

    /** Set every millepede constant to {@code value} (e.g. "0.0" for the nominal geometry). */
    static Document setAllConstants(Document doc, String value) {
        for (Element e : constantElements(doc)) e.setAttribute("value", value);
        return doc;
    }

    /** Set one constant; it must already exist in the compact. */
    static Document setConstant(Document doc, int id, String value) {
        for (Element e : constantElements(doc)) {
            if (Integer.parseInt(e.getAttributeValue("name")) == id) {
                e.setAttribute("value", value);
                return doc;
            }
        }
        throw new IllegalArgumentException("millepede constant " + id + " not in compact");
    }

    /** Set a constant, adding a new millepede_constant element if the compact does not have it. */
    static Document setOrAddConstant(Document doc, int id, String value) {
        for (Element e : constantElements(doc)) {
            if (Integer.parseInt(e.getAttributeValue("name")) == id) {
                e.setAttribute("value", value);
                return doc;
            }
        }
        Element e = new Element("millepede_constant");
        e.setAttribute("name", Integer.toString(id));
        e.setAttribute("value", value);
        tracker(doc).getChild("millepede_constants").addContent(e);
        return doc;
    }

    /** Replace constants by the given values (ids must exist). */
    static Document setConstants(Document doc, Map<Integer, String> values) {
        for (Map.Entry<Integer, String> e : values.entrySet()) setConstant(doc, e.getKey(), e.getValue());
        return doc;
    }

    /**
     * Build a Detector from the (edited) compact. The field map is removed and the
     * detector is given a unique name so that several variants can coexist in one JVM.
     */
    static Detector build(Document doc) throws Exception {
        Document d = (Document) doc.clone();
        Element root = d.getRootElement();
        root.removeChild("fields");
        Element info = root.getChild("info");
        String base = info.getAttributeValue("name");
        info.setAttribute("name", base + "_test" + COUNTER.incrementAndGet());
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        new XMLOutputter().output(d, bytes);
        return new GeometryReader().read(new ByteArrayInputStream(bytes.toByteArray()));
    }

    static Detector aligned() throws Exception {
        return build(compact(DETECTOR));
    }

    static Detector nominal() throws Exception {
        return build(setAllConstants(compact(DETECTOR), "0.0"));
    }

    /** Nominal geometry with only the given constants set. */
    static Detector nominalWith(Map<Integer, String> values) throws Exception {
        return build(setConstants(setAllConstants(compact(DETECTOR), "0.0"), values));
    }

    static Detector nominalWith(int id, double value) throws Exception {
        Map<Integer, String> m = new LinkedHashMap<Integer, String>();
        m.put(id, Double.toString(value));
        return nominalWith(m);
    }

    /** Millepede id: half (1 top, 2 bottom) * 10000 + type (1 translation, 2 rotation) * 1000 + dim * 100 + number. */
    static int milleId(boolean top, boolean rotation, int dim, int number) {
        return (top ? 1 : 2) * 10000 + (rotation ? 2 : 1) * 1000 + dim * 100 + number;
    }
}
