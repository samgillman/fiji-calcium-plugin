// Join outlines and Load outlines from a file (the person has the final word on the cells: both are a person's own changes,
// one Undo step each). Driven through the whole plugin on small synthetic recordings; no window is shown.
//   geometry  the joined outline is the union of the pieces, gaps of up to 2 pixels closed (only between two pieces) and holes
//             filled, checked against a pixel-by-pixel reference; pixels that touch only at a corner and pieces whose nearest
//             pixels have up to 2 pixels between them are linked; pieces further apart are refused with the true distance
//   join      shift-click and the ROI Manager's selection, the Join button, the joined cell's name, ID and record, one Undo
//             brings every piece back exactly, the cells in progress and Continue
//   walk      J in Check one by one: a click on the neighbour joins, the joined cell stays the one shown (J adds a third
//             piece), Esc changes nothing, Undo offers the pieces again
//   blind     joining and loading show nothing of the response; a join while blind is chosen blind, after the response it is not;
//             loaded cells are carried over from their file, never chosen blind, and so is a cell joined from a loaded piece
//   load      a .zip or one .roi: added, skipped, left out (said not to be cells) and refused counted, the cells yellow and
//             "loaded from <file>", one Undo, which also puts back where outlines came from; a cell joined from a loaded
//             piece stays carried over from the file in a second sitting
//   width     the new buttons do not make the window wider
// -Dcalcium.test.parts=geometry,join,... runs only those parts.
import ij.*
import ij.gui.*
import ij.io.RoiEncoder
import ij.plugin.frame.RoiManager
import ij.process.*
import javax.swing.*
import java.awt.event.KeyEvent
import java.util.concurrent.TimeUnit
import java.util.zip.ZipEntry
import java.util.zip.ZipOutputStream

String pluginPath = System.getProperty('calcium.test.plugin') ?: 'scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'
List<String> parts = System.getProperty('calcium.test.parts') ? System.getProperty('calcium.test.parts').split(',')*.trim() : ['geometry', 'join', 'walk', 'blind', 'load', 'width']
def onUI = { Closure c -> SwingUtilities.invokeAndWait(c as Runnable) }
def clean = { s -> s == null ? '' : s.toString().replaceAll('<[^>]+>', ' ').replaceAll('&nbsp;', ' ').replaceAll('\\s+', ' ').trim() }
def work = new File(System.getProperty('calcium.test.work') ?: 'build/test-output/join-and-load').absoluteFile; work.deleteDir(); work.mkdirs()

// Nothing may appear on screen. A window that opens all the same is closed at once and fails the test.
def appeared = Collections.synchronizedList([])
java.awt.Toolkit.defaultToolkit.addAWTEventListener({ event ->
    if (event.ID == java.awt.event.WindowEvent.WINDOW_OPENED) { appeared << ('' + event.window); event.window.dispose() }
} as java.awt.event.AWTEventListener, java.awt.AWTEvent.WINDOW_EVENT_MASK)

// 30 frames of 300 x 460. A round cell at (150, 100) that the suggestions cut into three wedges with gaps of about one pixel,
// as Cellpose does; single cells A and B in the same row; below, C1 and C2 one pixel apart, and E three pixels from C2.
int W = 300, H = 460
List A = [60, 70], B = [230, 60], P = [150, 100]
def C1 = new OvalRoi(51, 251, 18, 18), C2 = new OvalRoi(70, 250, 20, 20), E = new OvalRoi(93, 251, 18, 18)
def recording = { String title, int seed ->
    def random = new Random(seed); def stack = new ImageStack(W, H)
    (1..30).each { int f -> def ip = new ShortProcessor(W, H)
        for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) {
            double v = 100 + random.nextGaussian()
            if (Math.hypot(x - A[0], y - A[1]) < 9 || Math.hypot(x - B[0], y - B[1]) < 9 || Math.hypot(x - P[0], y - P[1]) < 16 || C1.contains(x, y) || C2.contains(x, y) || E.contains(x, y)) v += 30 + (f >= 15 ? 25 : 0)
            ip.set(x, y, (int) Math.round(v)) }
        stack.addSlice('' + f, ip) }
    new ImagePlus(title, stack)
}
def oval = { List c, int r = 9 -> new OvalRoi(c[0] - r, c[1] - r, 2 * r, 2 * r) }
// the pixels of an outline, as [x, y] pairs
def pixelsOf = { Roi r -> def m = r.getMask(); def b = r.getBounds(); int bx = (int) b.x, by = (int) b.y, bw = (int) b.width, bh = (int) b.height; Set s = [] as Set
    for (int y = 0; y < bh; y++) for (int x = 0; x < bw; x++) if (m == null || m.get(x, y) != 0) s << [bx + x, by + y]; s }
// one piece of pixels, traced as Cellpose's outlines are (a polygon along the pixel edges)
def traced = { Set px ->
    int x0 = px.collect { it[0] }.min(), y0 = px.collect { it[1] }.min(), x1 = px.collect { it[0] }.max(), y1 = px.collect { it[1] }.max()
    def ip = new ByteProcessor(x1 - x0 + 3, y1 - y0 + 3); px.each { ip.set(it[0] - x0 + 1, it[1] - y0 + 1, 255) }
    def first = px.min { a, b -> a[1] <=> b[1] ?: a[0] <=> b[0] }
    def wand = new Wand(ip); wand.autoOutline(first[0] - x0 + 1, first[1] - y0 + 1, 255d, 255d, Wand.FOUR_CONNECTED)
    int[] xs = (0..<wand.npoints).collect { wand.xpoints[it] + x0 - 1 } as int[], ys = (0..<wand.npoints).collect { wand.ypoints[it] + y0 - 1 } as int[]
    def roi = new PolygonRoi(xs, ys, wand.npoints, Roi.TRACED_ROI); assert pixelsOf(roi) == px : 'a wedge is one piece'; roi
}
// the round cell P cut into three wedges: no pixel within 0.7 pixel of the three cuts
List<Roi> WEDGES = (0..2).collect { int k ->
    Set px = [] as Set
    for (int y = P[1] - 17; y <= P[1] + 17; y++) for (int x = P[0] - 17; x <= P[0] + 17; x++) {
        double dx = x + 0.5 - P[0], dy = y + 0.5 - P[1]; if (dx * dx + dy * dy >= 16 * 16) continue
        double a = Math.atan2(dy, dx); if (a < 0) a += 2 * Math.PI
        if ((int) Math.floor(a / (2 * Math.PI / 3)) != k) continue
        boolean nearCut = (0..2).any { int c -> double t = c * 2 * Math.PI / 3, along = dx * Math.cos(t) + dy * Math.sin(t); (along > 0 ? Math.abs(-dx * Math.sin(t) + dy * Math.cos(t)) : Math.hypot(dx, dy)) < 0.7 }
        if (!nearCut) px << [x, y]
    }
    traced(px)
}
def suggestionOf = { Roi r, int grade, boolean blind = false -> double[] c = r.getContourCentroid(); [roi: r, grade: grade, ev: [grade, r.getContainedPoints().length, 0, 0, 5, 0, 0, 0] as double[], cx: (int) c[0], cy: (int) c[1], edge: false, blind: blind] }

RoiManager manager
ij.macro.Interpreter.batchMode = true
Prefs.set('calcium.steps.check_updates', false)
if (new File('/usr/bin/false').canExecute()) Prefs.set('calcium.steps.cellpose_python', '/usr/bin/false')   // Cellpose is never run here
onUI { manager = new RoiManager(false) }
RoiManager.metaClass.constructor = { boolean hidden -> manager }

def start = { ImagePlus imp, Map options = [:] ->
    Script script = new GroovyShell(getClass().classLoader, new Binding()).parse(new File(options.plugin ?: pluginPath))
    def loader = script.getClass().classLoader, binding = new Binding([CALCIUM_TEST_GUI: true]); script.setBinding(binding)
    List asked = []
    def Start = loader.loadClass('CalciumStartDialog')
    Start.metaClass.static.ask = { List labels, String pre, String folder, String fromDisk = null ->
        [recording: labels.find { it.contains(':  ' + imp.title + '   (') }, look: false, blind: options.all != true, folder: work.path, file: null] }
    Start.metaClass.static.askBlindFrames = { def steps -> (options.frames ?: [1, 10]) as int[] }
    def Outlines = loader.loadClass('CalciumOutlines')
    Outlines.metaClass.static.ask = { java.awt.Component parent, String title, String text, List choices -> asked << [title: title, text: text, choices: choices]; options.reply != null ? choices.indexOf(options.reply.call(title, text)) : -1 }
    script.run()
    def hooks = binding.getVariable('hooks'); hooks.Outlines = Outlines; hooks.Join = loader.loadClass('CalciumJoin')
    hooks
}
def measure = { hooks ->
    onUI { hooks.sensBox.setSelected(false); hooks.go.doClick() }
    long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(120); boolean busy = true
    while (busy && System.nanoTime() < end) { Thread.sleep(50); onUI { busy = !hooks.go.isEnabled() } }
    assert !busy : 'Measure and save did not finish'
    onUI { }
    String said = null; onUI { said = clean(hooks.result.text) }; said
}
def file = { hooks, String ending -> File dir = hooks.outDir; new File(dir, dir.name + ending) }
def text = { hooks, String ending -> file(hooks, ending).getText('UTF-8') }
def table = { hooks, String ending -> text(hooks, ending).readLines().collect { String line -> line.split(',', -1) as List } }
def registryOf = { hooks -> List rows = table(hooks, '_roi_registry.csv'); List head = rows[0]; rows.drop(1).collectEntries { List r -> [r[head.indexOf('ROI_ID')], [head, r].transpose().collectEntries { it }] } }
def chosenOf = { hooks -> table(hooks, '_cells_chosen_blind_or_after_response.csv').drop(1).collectEntries { [it[0], it[1]] } }
def key = { hooks, int code -> boolean taken = false; onUI { taken = hooks.walkKey(code, true); hooks.walkKey(code, false) }; taken }
def idOf = { hooks, Roi r -> hooks.Outlines.idOf(r) }
def cellAt = { hooks, int x, int y -> hooks.cellRois().findAll { it.contains(x, y) }.min { it.bounds.width * it.bounds.height } }
def stateAt = { hooks, int x, int y -> def all = hooks.cellRois(); def c = all.findAll { it.contains(x, y) }.min { it.bounds.width * it.bounds.height }; c == null ? null : hooks.stateOf(c, hooks.carriedIn(all)) }
def offered = { hooks -> hooks.openItems().findAll { it.kind == 'suggestion' }.collect { it.roi } }   // the suggestions on offer (shown kinds)
def held = { -> (0..<manager.getCount()).collect { [manager.getName(it), Base64.encoder.encodeToString(RoiEncoder.saveAsByteArray(manager.getRoi(it)))] } }
def centre = { Roi r -> double[] c = r.getContourCentroid(); [(int) c[0], (int) c[1]] }
def narrowest = { hooks -> int w = 0; onUI { def find; find = { java.awt.Container c -> c.getComponents().each { if (it instanceof JScrollPane && w == 0) { it.validate(); w = it.getViewport().getView().getMinimumSize().width as int }; if (it instanceof java.awt.Container) find(it) } }; find(hooks.frame.getContentPane()) }; w }
def close = { hooks -> onUI { hooks.changeRecording(0) } }
def writeZip = { File zip, List<List> entries -> zip.parentFile.mkdirs(); def out = new ZipOutputStream(new FileOutputStream(zip))
    try { entries.each { e -> out.putNextEntry(new ZipEntry(e[0] as String)); out.write(e[1] instanceof Roi ? RoiEncoder.saveAsByteArray(e[1] as Roi) : e[1] as byte[]); out.closeEntry() } } finally { out.close() }; zip }
def named = { Roi r, String name -> def copy = (Roi) r.clone(); copy.setName(name); copy }

try {
    if ('geometry' in parts) {
        Script script = new GroovyShell(getClass().classLoader, new Binding()).parse(new File(pluginPath))
        def Join = script.getClass().classLoader.loadClass('CalciumJoin')
        // the reference: a pixel outside the pieces is filled when pixels of two different pieces lie on either side of it, across,
        // down or diagonally, at most 3 steps apart; then everything the background around them does not reach
        def reference = { List<Roi> pieces ->
            List sets = pieces.collect { pixelsOf(it) }
            def label = { int x, int y -> sets.findIndexOf { it.contains([x, y]) } + 1 }
            Set union = [] as Set; sets.each { union.addAll(it) }
            int x0 = Math.max(0, union.collect { it[0] }.min() - 3), x1 = Math.min(W - 1, union.collect { it[0] }.max() + 3), y0 = Math.max(0, union.collect { it[1] }.min() - 3), y1 = Math.min(H - 1, union.collect { it[1] }.max() + 3)
            Set filled = new HashSet(union)
            for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) if (!union.contains([x, y]))
                if ([[1, 0], [0, 1], [1, 1], [1, -1]].any { d -> [[1, 1], [1, 2], [2, 1]].any { k -> int a = label(x - k[0] * d[0], y - k[0] * d[1]), b = label(x + k[1] * d[0], y + k[1] * d[1]); a != 0 && b != 0 && a != b } }) filled << [x, y]
            Set out = [] as Set; List queue = []
            for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) if ((x == x0 || x == x1 || y == y0 || y == y1) && !filled.contains([x, y])) { out << [x, y]; queue << [x, y] }
            while (queue) { def p = queue.remove(queue.size() - 1); [[1, 0], [-1, 0], [0, 1], [0, -1]].each { d -> def q = [p[0] + d[0], p[1] + d[1]]; if (q[0] >= x0 && q[0] <= x1 && q[1] >= y0 && q[1] <= y1 && !filled.contains(q) && !out.contains(q)) { out << q; queue << q } } }
            Set all = [] as Set; for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++) if (!out.contains([x, y])) all << [x, y]
            all
        }
        // parts that hang together side by side, and whether background is enclosed
        def parts4 = { Set px -> Set seen = [] as Set; int n = 0
            px.each { p -> if (seen.contains(p)) return; n++; List queue = [p]; seen << p
                while (queue) { def q = queue.remove(queue.size() - 1); [[1, 0], [-1, 0], [0, 1], [0, -1]].each { d -> def r = [q[0] + d[0], q[1] + d[1]]; if (px.contains(r) && !seen.contains(r)) { seen << r; queue << r } } } }
            n }
        def holed = { Set px -> int x0 = px.collect { it[0] }.min() - 1, x1 = px.collect { it[0] }.max() + 1, y0 = px.collect { it[1] }.min() - 1, y1 = px.collect { it[1] }.max() + 1
            Set out = [] as Set; List queue = [[x0, y0]]; out << [x0, y0]
            while (queue) { def q = queue.remove(queue.size() - 1); [[1, 0], [-1, 0], [0, 1], [0, -1]].each { d -> def r = [q[0] + d[0], q[1] + d[1]]; if (r[0] >= x0 && r[0] <= x1 && r[1] >= y0 && r[1] <= y1 && !px.contains(r) && !out.contains(r)) { out << r; queue << r } } }
            out.size() + px.size() < (x1 - x0 + 1) * (y1 - y0 + 1) }
        // the nearest two pixels of two sets, counted across, down or diagonally, whichever is more
        def apartBy = { Set a, Set b -> int best = Integer.MAX_VALUE; a.each { p -> b.each { q -> best = Math.min(best, Math.max(Math.abs(p[0] - q[0]), Math.abs(p[1] - q[1]))) } }; best }
        def joins = { String what, List<Roi> pieces -> Map got = Join.join(pieces, W, H); assert got.roi != null : what + ': ' + got.problem
            Set want = reference(pieces); assert pixelsOf(got.roi) == want && got.area == want.size() : what + ': the joined outline is not the reference'; got }
        // where the reference is still in parts: all of it, linked into one part without holes, each pixel added next to it
        def links = { String what, List<Roi> pieces -> Map got = Join.join(pieces, W, H); assert got.roi != null : what + ': ' + got.problem
            Set want = reference(pieces), back = pixelsOf(got.roi), union = [] as Set; pieces.each { union.addAll(pixelsOf(it)) }
            assert parts4(want) > 1 : what + ': the reference is one part already'
            assert back.containsAll(want) && parts4(back) == 1 && !holed(back) : what + ': not one outline holding the reference'
            assert (back - want).every { p -> (-1..1).any { dx -> (-1..1).any { dy -> want.contains([p[0] + dx, p[1] + dy]) } } } : what + ': a pixel added away from the pieces'
            assert got.area == back.size() && got.closed == (back - union).size(); got }
        def refuses = { String what, List<Roi> pieces -> Map got = Join.join(pieces, W, H); assert got.problem && got.roi == null : what + ' should be refused'; got.problem }
        assert joins('touching', [new Roi(20, 20, 10, 10), new Roi(30, 20, 10, 10)]).with { area == 200 && closed == 0 } : 'Touching pieces: the union, nothing more'
        assert joins('1 pixel apart', [new Roi(20, 20, 10, 10), new Roi(31, 20, 10, 10)]).with { area == 210 && closed == 10 }
        assert joins('2 pixels apart', [new Roi(20, 20, 10, 10), new Roi(32, 20, 10, 10)]).with { area == 220 && closed == 20 }
        assert refuses('3 pixels apart', [new Roi(20, 20, 10, 10), new Roi(33, 20, 10, 10)]) == 'These outlines do not touch: 3 pixels lie between them where they come closest.'
        assert refuses('one of three too far', [new Roi(20, 20, 10, 10), new Roi(30, 20, 10, 10), new Roi(60, 20, 10, 10)]) == 'These outlines do not all touch: 20 pixels lie between two of them where they come closest.'
        // a piece with a pixel that touches the rest only at a corner, as Cellpose's outlines can have: linked by one pixel
        def cornered = new PolygonRoi([10, 20, 20, 21, 21, 20, 20, 10] as int[], [30, 30, 40, 40, 41, 41, 40, 40] as int[], 8, Roi.FREEROI)
        assert pixelsOf(cornered).size() == 101 && pixelsOf(cornered).contains([20, 40]) && parts4(pixelsOf(cornered)) == 2 : 'The test piece has its corner pixel'
        assert links('a piece with a corner pixel', [cornered, new Roi(10, 20, 10, 10)]).with { area == 202 && closed == 1 }
        // a straight diagonal gap of 2 pixels: closed, and linked side by side
        assert links('a diagonal gap of 2 pixels', [new Roi(20, 20, 10, 10), new Roi(32, 32, 10, 10)]).with { area == 205 && closed == 5 }
        links('two ovals 2 pixels apart diagonally', [new OvalRoi(60, 60, 11, 15), new OvalRoi(73, 56, 9, 8)])
        // nearest pixels 2 pixels apart off the straight lines: the line between them
        assert links('two pixels, 2 apart and 1 down', [new Roi(20, 20, 1, 1), new Roi(23, 21, 1, 1)]).with { area == 5 && closed == 3 }
        assert refuses('a diagonal gap of 3 pixels', [new Roi(20, 20, 10, 10), new Roi(33, 33, 10, 10)]) == 'These outlines do not touch: 3 pixels lie between them where they come closest.'
        def split = new ShapeRoi(new Roi(100, 100, 5, 5)).or(new ShapeRoi(new Roi(110, 100, 5, 5)))
        assert refuses('a piece in two parts', [split, new Roi(100, 105, 5, 5)]) == 'One of these outlines is itself in parts more than 2 pixels apart.'
        joins('corners touching', [new Roi(20, 20, 10, 10), new Roi(30, 30, 10, 10)])
        joins('diagonal gap', [new Roi(20, 20, 10, 10), new Roi(31, 31, 10, 10)])
        assert refuses('one outline', [new Roi(20, 20, 10, 10)]) == 'It takes two or more outlines to join.'
        assert refuses('a line', [new Roi(20, 20, 10, 10), new Line(30, 20, 40, 30)]) == 'One of them is not an outline of an area.'
        // a notch of one piece is not a gap: only what lies between two pieces is filled; a notch that a second piece closes is a hole
        def notched = new PolygonRoi([20, 40, 40, 31, 31, 29, 29, 20] as int[], [20, 20, 30, 30, 26, 26, 30, 30] as int[], 8, Roi.POLYGON)
        assert joins('a notch left open', [notched, new Roi(40, 20, 10, 10)]).with { area == pixelsOf(notched).size() + 100 && closed == 0 } : 'A notch of one piece stays'
        assert joins('a notch closed', [notched, new Roi(20, 30, 20, 5)]).with { area == pixelsOf(notched).size() + 100 + 8 && closed == 8 } : 'A notch that the second piece closes is a hole, and filled'
        Map p = joins('the three wedges', WEDGES)
        Set disc = [] as Set; for (int y = P[1] - 17; y <= P[1] + 17; y++) for (int x = P[0] - 17; x <= P[0] + 17; x++) { double dx = x + 0.5 - P[0], dy = y + 0.5 - P[1]; if (dx * dx + dy * dy < 256) disc << [x, y] }
        Set back = pixelsOf(p.roi)
        assert back.containsAll(WEDGES.collect { pixelsOf(it) }.sum()) && p.roi.contains(P[0], P[1]) && p.closed > 0 && (disc - back).size() <= 6 && (back - disc).isEmpty() : 'The round cell comes back whole: ' + p.area + ' of its ' + disc.size() + ' pixels, ' + (disc - back).size() + ' missing, ' + (back - disc).size() + ' outside it'
        // a ring cut into four: the hole in the middle is filled
        def ring = (0..3).collect { int k -> Set px = [] as Set; for (int y = 60; y <= 140; y++) for (int x = 60; x <= 140; x++) { double dx = x - 100, dy = y - 100, r = Math.hypot(dx, dy), a = Math.atan2(dy, dx) + Math.PI; if (r >= 12 && r < 30 && (int) Math.floor(a / (Math.PI / 2)) == k && Math.abs(Math.sin(2 * a)) * r > 1.2) px << [x, y] }; traced(px) }
        Map g = joins('a ring of four', ring); assert g.roi.contains(100, 100) && pixelsOf(g.roi).contains([100, 100]) : 'The hole of a ring is filled'
        // random pairs of ovals 0 to 4 pixels apart: joined exactly when at most 2 pixels lie between their nearest pixels; the
        // reference outline whenever it is one part; refused pairs with the true number of pixels between them
        def random = new Random(5); int both = 0, linked = 0, apart = 0
        80.times { int k ->
            int w1 = 6 + random.nextInt(18), h1 = 6 + random.nextInt(18), w2 = 6 + random.nextInt(18), h2 = 6 + random.nextInt(18)
            def a = new OvalRoi(60, 60, w1, h1), b = new OvalRoi(60 + w1 + random.nextInt(6) - 2, 60 + random.nextInt(h1) - h2.intdiv(2), w2, h2)
            Map got = Join.join([a, b], W, H); int d = apartBy(pixelsOf(a), pixelsOf(b))
            assert (got.roi != null) == (d <= 3) : 'random pair ' + k + ': ' + (d - 1) + ' pixels between, ' + (got.problem ?: 'joined')
            if (got.problem) { assert got.problem == 'These outlines do not touch: ' + (d - 1) + ' pixels lie between them where they come closest.' : got.problem; apart++ }
            else if (parts4(reference([a, b])) == 1) { assert pixelsOf(got.roi) == reference([a, b]) : 'random pair ' + k; both++ }
            else { links('random pair ' + k, [a, b]); linked++ }
        }
        assert both > 20 && linked > 0 && apart > 5 : [both, linked, apart]
        // overlapping more than half of the smaller one
        def px = { Roi r -> Join.pixels(r) }
        assert Join.overlapsMostly(px(new Roi(10, 10, 10, 10)), px(new Roi(14, 10, 10, 10))) && !Join.overlapsMostly(px(new Roi(10, 10, 10, 10)), px(new Roi(15, 10, 10, 10))) && Join.overlapsMostly(px(new Roi(10, 10, 4, 4)), px(new Roi(0, 0, 40, 40)))
        println 'PASS: a joined outline is the union of the pieces with gaps of up to 2 pixels between two pieces closed and holes filled, pixel for pixel; pixels touching only at a corner and nearest pixels up to 2 apart are linked; pieces further apart are refused with the pixels between them (random pairs: ' + both + ' joined as the reference, ' + linked + ' linked, ' + apart + ' refused)'
    }

    if ('join' in parts) {
        def imp = recording('join.tif', 21); imp.show()
        def hooks = start(imp, [all: true])
        def Look = hooks.Join.classLoader.loadClass('CalciumCellAppearance')
        List sug = []
        String w1, joinedId, c2Id, c1Id
        onUI {
            sug = WEDGES.withIndex().collect { Roi r, int k -> suggestionOf(r, k == 2 ? 2 : 1) } + [suggestionOf(oval(A), 1), suggestionOf(C1, 1), suggestionOf(C2, 1), suggestionOf(E, 1)]
            hooks.proposals.addAll(sug); hooks.refresh(true)
            assert hooks.joinBtn.text == 'Join' && hooks.joinBtn.parent.is(hooks.undoBtn.parent) : 'Join sits with Remove selected and Undo'
            // nothing selected: Join says how to select
            assert !hooks.joinSelected()
            assert clean(hooks.editHint.text).startsWith('To join, select two or more outlines: shift-click each piece') && manager.getCount() == 0 && hooks.cellEdits.history.isEmpty()
            // shift-click picks suggestions, a second shift-click takes one out, a plain click forgets them
            def (x0, y0) = centre(WEDGES[0]); def (x1, y1) = centre(WEDGES[1]); def (x2, y2) = centre(WEDGES[2])
            assert hooks.clickCellAt(x0, y0, true) && hooks.joinPicks.size() == 1 && clean(hooks.editHint.text) == '1 outline selected to join. Shift-click the other pieces of the cell.'
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.getStrokeWidth() == 4f } == 1 : 'A suggestion picked for Join is drawn thick'
            assert hooks.clickCellAt(x0, y0, true) && hooks.joinPicks.isEmpty()
            assert !hooks.clickCellAt(250, 180, true) && hooks.joinPicks.isEmpty() : 'A shift-click on empty space picks nothing'
            hooks.clickCellAt(x0, y0, true); hooks.clickCellAt(x1, y1, true); assert hooks.joinPicks.size() == 2 && clean(hooks.editHint.text).startsWith('2 outlines selected to join. Shift-click another piece, or press Join')
            hooks.clickCellAt(250, 180); assert hooks.joinPicks.isEmpty() && manager.getCount() == 0 : 'A plain click starts a new selection'
            hooks.clickCellAt(x0, y0, true); hooks.clickCellAt(x1, y1, true)
            hooks.joinBtn.doClick()
            assert manager.getCount() == 1 && hooks.cellEdits.history.size() == 1 && clean(hooks.editHint.text).startsWith('Joined: 2 outlines are one cell now (white: chosen by you).') : clean(hooks.editHint.text)
            Map plan = hooks.Join.join([WEDGES[0], WEDGES[1]], W, H)
            joinedId = idOf(hooks, manager.getRoi(0))
            String bigger = WEDGES[0].getContainedPoints().length >= WEDGES[1].getContainedPoints().length ? idOf(hooks, WEDGES[0]) : idOf(hooks, WEDGES[1])
            assert joinedId == bigger : 'With no cell among the pieces the joined cell takes the ID of the largest suggestion'
            assert pixelsOf(manager.getRoi(0)) == pixelsOf(plan.roi) && clean(hooks.editHint.text).contains(plan.closed + ' pixels between the pieces or inside them were filled')
            assert hooks.chosenHow[joinedId].with { how == 'joined' && grade == 'likely' && checked == true && checkedHow == 'joined' && shape == 'joined' }
            assert !offered(hooks).any { it.is(WEDGES[0]) || it.is(WEDGES[1]) } && offered(hooks).any { it.is(WEDGES[2]) } : 'The joined suggestions are no longer offered; the third one is'
            assert hooks.refused.values().count { it.replaced && it.joined == joinedId && it.was == 'suggestion' } == 2 && hooks.refused.values().every { it.replaced }
            assert clean(hooks.status.text).startsWith('Cells chosen: 1') && !clean(hooks.status.text).contains('not yet checked') : 'A joined cell is chosen by a person'
            // the joined cell (picked in the ROI Manager by a shift-click) and the third wedge: one cell of three pieces, same name and ID
            String name = manager.getName(0)
            assert hooks.clickCellAt(x1, y1, true) && (manager.getSelectedIndexes() as List) == [0] && hooks.joinPicks.isEmpty() : 'A shift-click on a cell selects it in the ROI Manager'
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == java.awt.Color.white && it.getStrokeWidth() == 4f } == 1 : 'The selected cell is drawn thicker'

            hooks.clickCellAt(x2, y2, true); assert hooks.joinPicks.size() == 1
            hooks.joinBtn.doClick()
            assert manager.getCount() == 1 && idOf(hooks, manager.getRoi(0)) == joinedId && manager.getName(0) == name && manager.getRoi(0).contains(P[0], P[1])
            assert pixelsOf(manager.getRoi(0)).containsAll(WEDGES.collect { pixelsOf(it) }.sum()) && Math.abs(pixelsOf(manager.getRoi(0)).size() - hooks.Join.join(WEDGES, W, H).area) <= 6 : 'Joined in two steps or in one: about the same outline'
            assert !offered(hooks).any { it.is(WEDGES[2]) } && hooks.refused.values().count { it.replaced && it.joined == joinedId && it.was == 'cell' } == 1
            // Undo, twice: every piece back as it was
            hooks.undoBtn.doClick(); assert manager.getCount() == 1 && pixelsOf(manager.getRoi(0)) == pixelsOf(plan.roi) && offered(hooks).any { it.is(WEDGES[2]) }
            hooks.undoBtn.doClick(); assert manager.getCount() == 0 && hooks.refused.isEmpty() && hooks.chosenHow.isEmpty() && WEDGES.every { w -> offered(hooks).any { it.is(w) } }
        }
        println 'PASS: shift-click picks suggestions and cells for Join; with fewer than two Join says how to select; the joined cell takes the largest piece\'s ID, is checked and "joined"; the pieces are no longer offered; Undo brings them back'

        // two accepted cells joined from the ROI Manager's selection: the larger keeps its name and ID, the other leaves
        onUI {
            assert hooks.acceptAll() == 6
            c1Id = idOf(hooks, cellAt(hooks, 60, 260)); c2Id = idOf(hooks, cellAt(hooks, 80, 260))
            List before = held(); Map howBefore = hooks.chosenHow.collectEntries { k, v -> [k, new LinkedHashMap(v)] }
            int i1 = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == c1Id }, i2 = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == c2Id }
            manager.rename(i2, 'My big cell')
            before = held()
            manager.setSelectedIndexes([i1, i2] as int[]); hooks.joinBtn.doClick()
            assert manager.getCount() == 5 && clean(hooks.editHint.text).startsWith('Joined: 2 outlines are one cell now')
            int k = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == c2Id }
            assert manager.getName(k) == 'My big cell' && !(0..<manager.getCount()).any { idOf(hooks, manager.getRoi(it)) == c1Id } : 'The larger cell keeps its name and ID; the other leaves the list'
            assert !hooks.chosenHow.containsKey(c1Id) && hooks.chosenHow[c2Id].with { how == 'joined' && checked == true && checkedHow == 'joined' && shape == 'joined' && grade == 'likely' }
            assert (hooks.refused.values().findAll { it.replaced && it.joined == c2Id }.collect { it.id } as Set) == ([c1Id, c2Id] as Set)
            // the same two, with a cell three pixels away: refused, nothing changed
            int e = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == idOf(hooks, E) }
            List now = held(); int steps = hooks.cellEdits.history.size()
            manager.setSelectedIndexes([k, e] as int[]); assert !hooks.joinSelected()
            assert clean(hooks.editHint.text) == 'Not joined. These outlines do not touch: 3 pixels lie between them where they come closest. Join is for the pieces of one cell, with gaps of up to 2 pixels between them.' : clean(hooks.editHint.text)
            assert held() == now && hooks.cellEdits.history.size() == steps
            // one Undo: both cells back, byte for byte, with their names and what was known of them
            hooks.undoBtn.doClick()
            assert held() == before && hooks.chosenHow.keySet() == howBefore.keySet() && hooks.chosenHow[c1Id].how == 'accepted together' && hooks.chosenHow[c2Id].how == 'accepted together' && hooks.refused.isEmpty()
        }
        println 'PASS: two cells selected in the ROI Manager join into the larger one, with its name and ID; pieces three pixels apart are refused and nothing changes; one Undo restores both cells byte for byte'

        // joinOutlines, as the integrator calls it: IDs, suggestion entries and outlines
        onUI {
            Map got = hooks.joinOutlines([c1Id, cellAt(hooks, 80, 260)])
            assert got.joined && got.id == c2Id && got.pieces == 2 && got.closed > 0 && hooks.cellEdits.history.last().label == 'join 2 outlines'
            hooks.undoBtn.doClick()
            assert hooks.joinOutlines([c1Id]).problem == 'It takes two or more outlines to join.'
            assert hooks.joinOutlines([c1Id, c1Id, cellAt(hooks, 60, 260)]).problem == 'It takes two or more outlines to join.' : 'The same cell twice is one piece'
            assert hooks.joinOutlines([c1Id, new OvalRoi(200, 400, 10, 10)]).problem == 'One of these outlines is neither a cell nor a suggestion on offer.'
            String wedgeCell = idOf(hooks, cellAt(hooks, centre(WEDGES[0])[0], centre(WEDGES[0])[1]))
            Map third = sug.find { it.roi.is(WEDGES[2]) }
            // the entry of a suggestion that was clicked since, and is a cell now: that cell
            int steps = hooks.cellEdits.history.size()
            hooks.clickCellAt(centre(WEDGES[2])[0], centre(WEDGES[2])[1]); assert !offered(hooks).any { it.is(WEDGES[2]) } && hooks.cellEdits.history.size() == steps + 1
            got = hooks.joinOutlines([third, wedgeCell]); assert got.joined && got.pieces == 2 && got.carried == null && got.edge == false : got
            hooks.undoBtn.doClick(); hooks.undoBtn.doClick(); assert offered(hooks).any { it.is(WEDGES[2]) } && hooks.cellEdits.history.size() == steps
            // a cell and a suggestion on offer: the cell keeps its ID, whatever the sizes
            got = hooks.joinOutlines([third, wedgeCell], 'join from a proposal')
            assert got.joined && got.id == wedgeCell && hooks.cellEdits.history.last().label == 'join from a proposal' && !offered(hooks).any { it.is(WEDGES[2]) }
            assert hooks.chosenHow[wedgeCell].grade == 'likely'
            got = hooks.joinOutlines([wedgeCell, WEDGES[1]])   // the other wedge's outline, accepted as a cell: found by its shape
            assert got.joined && got.id == wedgeCell && got.pieces == 2 && manager.getRoi((0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == wedgeCell }).contains(P[0], P[1])
            joinedId = wedgeCell
            hooks.joinOutlines([c1Id, c2Id])
        }
        println 'PASS: joinOutlines joins cells given by ID or outline and suggestions given by their entry, with the change named as asked; it refuses one piece and outlines that are neither'

        // measured: the record says joined; the pieces are neither measured nor "not cells"
        String said = measure(hooks)
        assert said.contains('4 cells measured') : said
        Map reg = registryOf(hooks)
        assert reg.size() == 4 && !reg.containsKey(c1Id) && reg[joinedId].with { Chosen_how == 'joined' && Checked_by_person == 'true' && Checked_how == 'joined' && Shape_changed == 'joined' }
        assert reg[c2Id].Chosen_how == 'joined' && reg.values().count { it.Chosen_how == 'accepted together' && it.Checked_by_person == 'false' } == 2
        assert !file(hooks, '_outlines_looked_at_not_cells.csv').exists() : 'Joined pieces are not outlines refused as not cells'
        String record = text(hooks, '_what_was_done.txt')
        assert record.contains('Checked by a person: 2 of the 4 measured cells. 2 were accepted together and not looked at one by one: first pass.') : record.readLines().findAll { it.contains('Checked by a person') }
        // with every cell checked, the record names joining among the ways
        onUI { hooks.checkBtn.doClick(); hooks.keepBtn.doClick(); hooks.keepBtn.doClick(); if (hooks.walk() != null) hooks.stopCheckBtn.doClick() }
        measure(hooks)
        assert text(hooks, '_what_was_done.txt').contains('Checked by a person: all 4 measured cells (each one clicked, drawn, redrawn, joined or kept one by one).')
        println 'PASS: measured, a joined cell is "joined", checked by a person, its shape changed; a joined piece is not in the tables and not among the refused outlines'

        // the cells in progress keep the joins; Continue brings them back, and the pieces are not offered again
        onUI { hooks.writeProgress() }
        List saved = hooks.progressCsv.getText('UTF-8').readLines().collect { it.split(',', -1) as List }; List head = saved[0]
        List replacedRows = saved.drop(1).findAll { it[0] == 'replaced' }
        assert replacedRows.size() == 6 && replacedRows.count { it[head.indexOf('Was')] == 'suggestion' } == 1 && replacedRows.every { it[head.indexOf('Key')].startsWith('r:') } : 'Every joined piece is kept aside, with what it was: ' + replacedRows.collect { it.take(6) }
        assert saved.drop(1).find { it[0] == 'cell' && it[head.indexOf('ROI_ID')] == joinedId }[head.indexOf('Chosen_how')] == 'joined'
        close(hooks)
        hooks = start(imp, [all: true])
        onUI {
            hooks.proposals.addAll(WEDGES.collect { suggestionOf(it, 1) }); hooks.resumeBtn.doClick()
            assert manager.getCount() == 4 && hooks.chosenHow[joinedId].how == 'joined' && hooks.refused.values().count { it.replaced } == 6
            hooks.cellEdits.remove([(0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == joinedId }]); hooks.refresh(true)
            assert offered(hooks).isEmpty() : 'After Continue the joined pieces stay joined: with the joined cell removed they are not offered again'
        }
        println 'PASS: the cells in progress keep each join and its pieces; Continue brings them back and the pieces stay joined'

        // a cell joined at the picture's edge while the edge box is ticked: the message says it is left out
        onUI {
            hooks.edgeBox.setSelected(false)
            hooks.proposals.addAll([new Roi(10, 420, 8, 8), new Roi(18, 420, 8, 8)].collect { suggestionOf(it, 1) + [edge: true] }); hooks.refresh(true)
            assert hooks.acceptAll() == 2
            hooks.edgeBox.setSelected(true); hooks.refresh(true)
            int i = (0..<manager.getCount()).find { manager.getRoi(it).contains(13, 423) }, j = (0..<manager.getCount()).find { manager.getRoi(it).contains(21, 423) }
            manager.setSelectedIndexes([i, j] as int[]); hooks.joinBtn.doClick()
            assert clean(hooks.editHint.text) == 'Joined: 2 outlines are one cell now (white: chosen by you). It is within 40 pixels of the picture\'s edge and left out while the edge box is ticked. Undo brings the pieces back.' : clean(hooks.editHint.text)
            hooks.undoBtn.doClick(); hooks.undoBtn.doClick()
        }
        close(hooks); imp.close()
        println 'PASS: a cell joined at the picture\'s edge while the edge box is ticked is said to be left out'
    }

    if ('walk' in parts) {
        def imp = recording('walk.tif', 22); imp.show()
        def hooks = start(imp, [all: true])
        String id
        onUI {
            hooks.proposals.addAll([suggestionOf(oval(A), 1)] + WEDGES.withIndex().collect { Roi r, int k -> suggestionOf(r, k == 2 ? 2 : 1) } + [suggestionOf(C1, 1), suggestionOf(C2, 1)]); hooks.refresh(true)
            hooks.checkBtn.doClick()
            assert hooks.walk().item.roi.contains(A[0], A[1]) && hooks.joinKeyBtn.parent.is(hooks.keepBtn.parent) : 'J sits with Keep, Not a cell and Redraw'
            assert clean(hooks.nextLine.text).contains('J join with a neighbour')
            hooks.keepBtn.doClick()
        }
        Map item = null; onUI { item = hooks.walk().item }
        Roi first = item.roi as Roi
        assert item.kind == 'suggestion' && WEDGES.any { it.is(first) } : 'The walk is on a wedge'
        Roi neighbour = WEDGES.find { !it.is(first) && hooks.Join.join([first, it], W, H).roi != null }
        int steps0 = 0; onUI { steps0 = hooks.cellEdits.history.size() }
        // J, then Esc: nothing joined
        assert key(hooks, KeyEvent.VK_J)
        onUI { assert hooks.walk().join == true && clean(hooks.walkLine.text).startsWith('Join: click the neighbouring outline that is part of the same cell') }
        assert key(hooks, KeyEvent.VK_K) && key(hooks, KeyEvent.VK_N)
        onUI { assert hooks.walk().join == true && hooks.walk().item.is(item) && hooks.cellEdits.history.size() == steps0 : 'While the neighbour is to be clicked the other keys wait' }
        assert key(hooks, KeyEvent.VK_ESCAPE)
        onUI { assert hooks.walk() != null && hooks.walk().join == false && clean(hooks.walkLine.text).contains('Join left: nothing was joined.') && hooks.cellEdits.history.size() == steps0 && manager.getCount() == 1 }
        // J (the button), then clicks: on nothing, on the outline shown, on the neighbour
        onUI {
            hooks.joinKeyBtn.doClick(); assert hooks.walk().join == true
            assert hooks.clickCellAt(250, 180) && clean(hooks.walkLine.text).contains('there is no other outline there') && hooks.walk().join == true
            def (fx, fy) = centre(first); assert hooks.clickCellAt(fx, fy) && clean(hooks.walkLine.text).contains('that is the outline shown') && hooks.walk().join == true
            def (nx, ny) = centre(neighbour); assert hooks.clickCellAt(nx, ny)
            Map now = hooks.walk().item
            assert now.kind == 'cell' && hooks.walk().join == false && manager.getCount() == 2 && clean(hooks.walkLine.text).contains('Joined: 2 outlines are one cell now, checked by you. J adds another piece; K goes on.')
            id = now.id; assert hooks.chosenHow[id].how == 'joined' && hooks.walk().done.contains('c:' + id) && hooks.walk().done.contains(item.key)
        }
        // J again: the third wedge joins the joined cell, which keeps its ID
        Roi third = WEDGES.find { !it.is(first) && !it.is(neighbour) }
        assert key(hooks, KeyEvent.VK_J)
        onUI { def (tx, ty) = centre(third); assert hooks.clickCellAt(tx, ty) && hooks.walk().item.id == id && manager.getCount() == 2 && cellAt(hooks, P[0], P[1]) != null && idOf(hooks, cellAt(hooks, P[0], P[1])) == id }
        // Undo: the third wedge is offered again and the two-piece cell is shown
        onUI {
            hooks.undoBtn.doClick()
            assert hooks.walk().item.id == id && clean(hooks.walkLine.text).contains('Undone: decide on this outline again.') && offered(hooks).any { it.is(third) }
            assert !cellAt(hooks, P[0], P[1])?.with { idOf(hooks, it) == id && pixelsOf(it).size() > 700 }
        }
        // K goes on: the next outline
        assert key(hooks, KeyEvent.VK_K)
        onUI { assert hooks.walk().item.key != 'c:' + id }
        // a suggestion shown, a cell clicked: the cell keeps its ID; Undo offers that cell again
        assert key(hooks, KeyEvent.VK_ESCAPE)
        onUI {
            assert hooks.walk() == null
            hooks.undoBtn.doClick(); hooks.undoBtn.doClick(); assert manager.getCount() == 0
            hooks.acceptAll(); assert manager.getCount() == 5   // A, two wedges, C1, C2 (the third wedge is unsure)
            String wedgeId = idOf(hooks, cellAt(hooks, centre(WEDGES[0])[0], centre(WEDGES[0])[1]))
            hooks.checkBtn.doClick()
            while (hooks.walk() != null && !(hooks.walk().item.kind == 'suggestion' && hooks.walk().item.roi.is(WEDGES[2]))) hooks.skipBtn.doClick()
            assert hooks.walk() != null : 'The unsure wedge is shown'
            Roi cellNext = [WEDGES[0], WEDGES[1]].find { hooks.Join.join([WEDGES[2], it], W, H).roi != null }
            String cellNextId = idOf(hooks, cellAt(hooks, centre(cellNext)[0], centre(cellNext)[1]))
            hooks.joinKeyBtn.doClick(); hooks.clickCellAt(centre(cellNext)[0], centre(cellNext)[1])
            assert hooks.walk().item.id == cellNextId && hooks.walk().done.contains('c:' + cellNextId)
            hooks.undoBtn.doClick()
            assert !hooks.walk().done.contains('c:' + cellNextId) && hooks.walk().item.roi.is(WEDGES[2]) : 'Undo offers the cell it brings back again'
            hooks.stopCheckBtn.doClick()
        }
        close(hooks); imp.close()
        println 'PASS: J in Check one by one: Esc changes nothing; a click on empty space or on the outline shown keeps J on; a click on the neighbour joins and the joined cell stays shown; J adds a third piece; Undo offers the pieces again'
    }

    if ('blind' in parts) {
        def imp = recording('blindjoin.tif', 23); imp.show()
        def hooks = start(imp)
        // L1 a cell of its own; L2 a small piece beside A, side by side with it
        File loadFile = writeZip(new File(work, 'files/cells.zip'), [['L1.roi', named(oval(B), 'L1')], ['L2.roi', named(new Roi(69, 66, 3, 8), 'L2')]])
        String cId, wId, lId, aId
        onUI {
            assert hooks.steps.blind && !hooks.responseSeen()
            hooks.proposals.addAll([suggestionOf(C1, 1, true), suggestionOf(C2, 1, true), suggestionOf(oval(A), 1, true)] + WEDGES.collect { suggestionOf(it, 1, true) }); hooks.refresh(true)
            hooks.acceptAll()
            cId = hooks.joinOutlines([cellAt(hooks, 60, 260), cellAt(hooks, 80, 260)]).id
            aId = idOf(hooks, cellAt(hooks, A[0], A[1]))
            Map got = hooks.loadOutlines(loadFile); assert got.added == 2 : got
            lId = idOf(hooks, cellAt(hooks, B[0], B[1]))
            // the loaded piece joined into the larger cell chosen blind: the cell keeps its ID, and part of it came from the file
            int i = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == aId }, j = (0..<manager.getCount()).find { manager.getRoi(it).contains(70, 70) && idOf(hooks, manager.getRoi(it)) != aId }
            manager.setSelectedIndexes([i, j] as int[]); hooks.joinBtn.doClick()
            String said = clean(hooks.editHint.text)
            assert said.startsWith('Joined: 2 outlines are one cell now (white: checked by you). It is recorded as carried over from the file cells.zip, as a piece of it was: never as chosen blind.') && said.endsWith('Undo brings the pieces back.') : said
            assert hooks.carriedIn(hooks.cellRois())[aId] == 'the file cells.zip' && cellAt(hooks, 70, 70) != null && idOf(hooks, cellAt(hooks, 70, 70)) == aId
            assert !hooks.responseSeen() && hooks.trace.vals == null && hooks.steps.blind : 'Joining and loading show nothing of the response'
        }
        measure(hooks)
        Map chosen = chosenOf(hooks)
        assert chosen[cId] == 'blind (frames 1-10)' : 'A join while choosing blind is chosen blind: ' + chosen[cId]
        assert chosen[lId] == 'carried over from the file cells.zip' : 'A loaded cell is carried over from its file: ' + chosen[lId]
        assert chosen[aId] == 'carried over from the file cells.zip' : 'A cell joined from a loaded piece is carried over from its file, never chosen blind: ' + chosen[aId]
        assert registryOf(hooks)[lId].Selection_basis == 'Carried over from the file cells.zip' && registryOf(hooks)[aId].with { Selection_basis == 'Carried over from the file cells.zip' && Chosen_how == 'joined' }
        String record = text(hooks, '_what_was_done.txt')
        assert record.contains('Carried over: the outlines of 2 of the 6 cells were carried over from the file cells.zip. They were not chosen on this recording and are never counted as chosen blind.') : record.readLines().findAll { it.contains('Carried') }
        // after the response was shown a join is not blind
        onUI { hooks.reveal(); wId = hooks.joinOutlines(WEDGES.collect { w -> cellAt(hooks, centre(w)[0], centre(w)[1]) }).id }
        measure(hooks)
        chosen = chosenOf(hooks)
        assert chosen[wId] == 'after the response was shown' && chosen[cId] == 'blind (frames 1-10)' && chosen[lId] == 'carried over from the file cells.zip' && chosen[aId] == chosen[lId] : chosen
        close(hooks); imp.close()
        println 'PASS: joining and loading keep blind choosing blind; a join while blind is chosen blind and one after the response is not; a loaded cell, and a cell joined from a loaded piece, are carried over from the file, never chosen blind'
    }

    if ('load' in parts) {
        def imp = recording('load.tif', 24); imp.show()
        def hooks = start(imp, [all: true])
        onUI { [oval(A), C2].each { r -> hooks.steps.colourPic.setRoi(r); hooks.addBtn.doClick() }; assert manager.getCount() == 2 }
        String ownId = 'Cell_0123456789abcdef0123456789abcdef'
        def withId = named(oval(B), 'L1'); withId.setProperty('calcium.roi.id', ownId)
        byte[] junk = 'not an outline'.getBytes('UTF-8')
        File zip = writeZip(new File(work, 'files/cells.zip'), [
            ['L1.roi', withId],                                       // added, keeps its ID and name
            ['L2.roi', named(oval([150, 330]), 'L2')],                // added
            ['L3.roi', named(oval(A), 'L3')],                         // the same as a cell there: skipped
            ['L4.roi', named(new OvalRoi(84, 250, 20, 20), 'L4')],    // overlaps C2 by less than half: added
            ['L5.roi', named(new OvalRoi(76, 252, 20, 20), 'L5')],    // overlaps C2 by more than half: skipped
            ['L6.roi', named(new OvalRoi(290, 300, 20, 20), 'L6')],   // partly outside the picture: refused
            ['L7.roi', named(new Line(10, 10, 60, 60), 'L7')],        // a line: refused
            ['L8.roi', named(oval([150, 331]), 'L8')],                // the same as L2, added just before: skipped
            ['L9.roi', named(oval([20, 400]), 'L9')],                 // at the edge: added, left out while the box is ticked
            ['notes.txt', junk],                                      // not an outline file: not counted
            ['broken.roi', junk]])                                    // cannot be read: refused
        List before = held()
        onUI {
            Map got = hooks.loadOutlines(zip)
            assert got.added == 4 && got.skipped == 3 && got.refused == 3 && got.edge == 1 && got.reasons == ['not inside the picture': 1, 'not an outline of an area': 1, 'could not be read': 1] : got
            hooks.loadSaid(got)
            assert clean(hooks.editHint.text) == 'Loaded from cells.zip: 4 added as cells not yet checked (yellow), 3 skipped (each overlaps a cell already there by more than half), 3 refused (1 not inside the picture, 1 not an outline of an area, 1 could not be read). 1 of those added is at the picture\'s edge and left out while the edge box is ticked. They are recorded as carried over from the file, never as chosen blind. Undo takes the whole load back.' : clean(hooks.editHint.text)
            assert manager.getCount() == 6 && hooks.cellEdits.history.size() == 3 && hooks.cellEdits.history.last().label == 'load 4 outlines from cells.zip'
            assert (2..5).collect { manager.getName(it) } == ['L1', 'L2', 'L4', 'L9'] && idOf(hooks, manager.getRoi(2)) == ownId : 'The file\'s names, and an ID the file gives, are kept'
            Map carried = hooks.carriedIn(hooks.cellRois())
            (2..5).each { int i -> String id = idOf(hooks, manager.getRoi(i)); assert hooks.chosenHow[id].with { how == 'loaded from cells.zip' && checked == false } && carried[id] == 'the file cells.zip' }
            assert clean(hooks.status.text).startsWith('Cells chosen: 5 (3 not yet checked) (+1 at the edge, left out)') : clean(hooks.status.text)
            def Look = hooks.Join.classLoader.loadClass('CalciumCellAppearance')
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == Look.UNCHECKED } == 3 : 'The loaded cells are drawn yellow'
            hooks.undoBtn.doClick()
            assert held() == before && !hooks.chosenHow.keySet().any { it == ownId } : 'One Undo takes the whole load back'
            // the button, with the chooser of the test; a single .roi; files with nothing to load
            File one = new File(work, 'files/one.roi'); one.bytes = RoiEncoder.saveAsByteArray(named(oval([150, 330]), 'single'))
            hooks.setOutlineChooser { -> one }; hooks.loadBtn.doClick()
            assert manager.getCount() == 3 && manager.getName(2) == 'single' && clean(hooks.editHint.text) == 'Loaded from one.roi: 1 added as cells not yet checked (yellow), 0 skipped, 0 refused. They are recorded as carried over from the file, never as chosen blind. Undo takes the whole load back.' : clean(hooks.editHint.text)
            hooks.loadBtn.doClick()
            assert manager.getCount() == 3 && clean(hooks.editHint.text).startsWith('Nothing loaded from one.roi: 0 added as cells not yet checked (yellow), 1 skipped (it overlaps a cell already there by more than half), 0 refused.') : clean(hooks.editHint.text)
            File empty = new File(work, 'files/empty.zip'); empty.text = 'not a zip'
            hooks.loadSaid(hooks.loadOutlines(empty)); assert clean(hooks.editHint.text) == 'Not loaded: empty.zip holds no outlines.'
            hooks.setOutlineChooser { -> null }; int n = manager.getCount(); hooks.loadBtn.doClick(); assert manager.getCount() == n : 'Cancel in the chooser loads nothing'
            hooks.undoBtn.doClick(); assert held() == before
            // an outline a person said is not a cell is left out; one sharing 30 to 50 % of its pixels with a cell is counted
            Map s = suggestionOf(oval([150, 200]), 1); hooks.proposals.add(s); hooks.refresh(true)
            hooks.checkBtn.doClick(); assert hooks.walk().item.roi.is(s.roi); hooks.notCellBtn.doClick(); if (hooks.walk() != null) hooks.stopCheckBtn.doClick()
            assert hooks.refused.values().count { !it.replaced && it.was == 'suggestion' } == 1
            File more = writeZip(new File(work, 'files/more.zip'), [['M1.roi', named(oval([150, 200]), 'M1')], ['M2.roi', named(new OvalRoi(60, 61, 18, 18), 'M2')]])
            Map gotMore = hooks.loadOutlines(more)
            assert gotMore.added == 1 && gotMore.skipped == 0 && gotMore.notCells == 1 && gotMore.overlapping == 1 && gotMore.refused == 0 : gotMore
            hooks.loadSaid(gotMore)
            assert clean(hooks.editHint.text) == 'Loaded from more.zip: 1 added as cells not yet checked (yellow), 0 skipped, 1 not added because you said it is not a cell (with "not cells" shown, a click on it takes that back), 0 refused. 1 of those added overlaps another cell by 30 to 50 % of the smaller of the two: Check one by one shows it. They are recorded as carried over from the file, never as chosen blind. Undo takes the whole load back.' : clean(hooks.editHint.text)
            hooks.undoBtn.doClick(); hooks.undoBtn.doClick(); hooks.proposals.removeAll { it.is(s) }; hooks.refresh(true)
            assert held() == before && hooks.refused.isEmpty()
            // Undo puts back where an outline came from: a cell removed, the same outline loaded, both undone: the cell is its own again
            String aId = idOf(hooks, cellAt(hooks, A[0], A[1]))
            hooks.cellEdits.remove([(0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == aId }]); hooks.refresh(true)
            File same = new File(work, 'files/same.roi'); same.bytes = RoiEncoder.saveAsByteArray(oval(A))
            assert hooks.loadOutlines(same).added == 1 && hooks.carriedIn(hooks.cellRois())[aId] == 'the file same.roi'
            hooks.undoBtn.doClick(); hooks.undoBtn.doClick()
            assert held() == before && !hooks.carriedIn(hooks.cellRois()).containsKey(aId) && hooks.stateOf(cellAt(hooks, A[0], A[1]), hooks.carriedIn(hooks.cellRois())).how == 'drawn by hand' : 'After Undo the cell is its own again'
            hooks.loadOutlines(zip)
        }
        println 'PASS: Load outlines adds a file\'s outlines as cells not yet checked, "loaded from" the file, with their names; skips outlines that mostly cover a cell or an outline said not to be a cell; refuses outlines outside the picture, lines and broken entries; says the numbers; one Undo takes it back, with where the outlines came from'

        // measured: carried over from the file; a loaded cell kept one by one is checked, and still carried over
        onUI { hooks.checkBtn.doClick(); hooks.keepBtn.doClick(); hooks.stopCheckBtn.doClick() }
        measure(hooks)
        Map reg = registryOf(hooks)
        List loaded = reg.values().findAll { it.Chosen_how == 'loaded from cells.zip' }
        assert loaded.size() == 4 && loaded.every { it.Selection_basis == 'Carried over from the file cells.zip' } && loaded.count { it.Checked_by_person == 'true' } == 1 && loaded.count { it.Included_in_measurement == 'false' } == 1
        assert text(hooks, '_what_was_done.txt').contains('Carried over: the outlines of 3 of the 5 cells were carried over from the file cells.zip.')
        // a loaded cell joined with a smaller piece drawn here: it keeps its ID and stays carried over from the file
        String l2Id
        onUI {
            l2Id = idOf(hooks, cellAt(hooks, 150, 330))
            hooks.steps.colourPic.setRoi(new Roi(159, 326, 3, 8)); hooks.addBtn.doClick()
            int i = (0..<manager.getCount()).find { idOf(hooks, manager.getRoi(it)) == l2Id }, j = (0..<manager.getCount()).find { manager.getRoi(it).contains(160, 330) }
            manager.setSelectedIndexes([i, j] as int[]); hooks.joinBtn.doClick()
            String said = clean(hooks.editHint.text)
            assert said.startsWith('Joined: 2 outlines are one cell now (white: checked by you). It is recorded as carried over from the file cells.zip, as a piece of it was: never as chosen blind.') : said
            assert idOf(hooks, cellAt(hooks, 160, 330)) == l2Id && hooks.chosenHow[l2Id].how == 'joined'
        }
        measure(hooks)
        Map basisThen = registryOf(hooks)[l2Id]
        assert basisThen.Selection_basis == 'Carried over from the file cells.zip' && basisThen.Chosen_how == 'joined' && basisThen.Checked_by_person == 'true' : basisThen
        // a second sitting: the loaded cells, and the cell joined from one, are still carried over from their file
        onUI { hooks.writeProgress() }
        List saved = hooks.progressCsv.getText('UTF-8').readLines().collect { it.split(',', -1) as List }; List head = saved[0]
        assert saved.drop(1).find { it[head.indexOf('ROI_ID')] == l2Id }.with { it[head.indexOf('Chosen_how')] == 'joined' && it[head.indexOf('Carried_over')] == 'Carried over from the file cells.zip' }
        assert saved.drop(1).findAll { it[0] == 'cell' && it[head.indexOf('Carried_over')] == '' }.size() == 2 : 'The cells drawn here are not carried over'
        close(hooks)
        hooks = start(imp, [all: true])
        onUI { hooks.resumeBtn.doClick(); Map carried = hooks.carriedIn(hooks.cellRois()); assert carried.size() == 4 && carried.values().every { it == 'the file cells.zip' } && carried.containsKey(l2Id) : carried }
        measure(hooks)
        Map basisNow = registryOf(hooks)[l2Id]
        assert basisNow.Selection_basis == basisThen.Selection_basis && basisNow.Chosen_how == 'joined' : basisNow
        assert text(hooks, '_what_was_done.txt').contains('Carried over: the outlines of 3 of the 5 cells were carried over from the file cells.zip.')
        // the question at a start names a file as a file
        assert hooks.Outlines.held(['the file cells.zip'] as Set, 1) == 'The ROI Manager holds 1 outline loaded from the file cells.zip.'
        assert hooks.Outlines.held(['the file cells.zip', 'P3 Run1'] as Set, 3) == 'The ROI Manager holds 3 outlines from other recordings and files.'
        assert hooks.Outlines.held(['the file a.zip', 'the file b.zip', ''] as Set, 3) == 'The ROI Manager holds 3 outlines from several files or from before.'
        assert hooks.Outlines.held(['P3 Run1'] as Set, 3) == 'The ROI Manager holds 3 outlines from another recording: P3 Run1.'
        close(hooks); imp.close()
        println 'PASS: loaded cells are measured as carried over from their file, also after Check one by one, when joined with a piece drawn here, and in a second sitting'
    }

    if ('width' in parts) {
        def imp = recording('width.tif', 25); imp.show()
        def hooks = start(imp, [all: true])
        int with = narrowest(hooks)
        onUI { hooks.joinBtn.visible = false }; int without = narrowest(hooks); onUI { hooks.joinBtn.visible = true }
        assert with == without : 'Join makes the window wider: ' + with + ' instead of ' + without
        onUI { hooks.moreBtn.doClick(); assert hooks.moreRows.visible && hooks.moreBtn.text == 'Draw or load  ▾' }
        int open = narrowest(hooks); onUI { hooks.loadBtn.visible = false }; int openWithout = narrowest(hooks); onUI { hooks.loadBtn.visible = true; hooks.moreBtn.doClick() }
        assert open == openWithout && open == with : 'Load outlines makes the window wider: ' + open
        onUI { hooks.proposals.add(suggestionOf(oval(A), 1)); hooks.refresh(true); hooks.checkBtn.doClick(); assert hooks.walkRows.visible }
        int walking = narrowest(hooks); onUI { hooks.joinKeyBtn.visible = false }; int walkingWithout = narrowest(hooks); onUI { hooks.joinKeyBtn.visible = true; hooks.stopCheckBtn.doClick() }
        assert walking == walkingWithout && walking == with : 'Join (J) makes the window wider: ' + walking
        close(hooks); imp.close()
        println 'PASS: Join, Load outlines and Join (J) fit the window as it was (' + with + ' pixels at the narrowest)'
    }
    assert appeared.isEmpty() : 'Windows appeared on screen: ' + appeared
} catch (Throwable failure) {
    failure.printStackTrace()
    System.exit(1)
}
System.exit(0)
