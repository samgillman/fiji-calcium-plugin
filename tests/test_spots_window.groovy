// Ionomycin spots in the plugin window: the button (the chooser starts in the recording's folder), the Show switch "ionomycin
// spots" (on once there are spots), the marks on the picture, the counts in the status line, Check one by one with the doubtful
// outlines first, Next spot in no outline, the join proposals, a recording that is refused, and what Measure and save writes.
// For the same outlines the raw, background and corrected tables are the same with and without spots, and the registry only
// gains its last column. Driven through the whole plugin on small synthetic recordings; no window is shown.
import ij.*
import ij.gui.*
import ij.plugin.frame.RoiManager
import ij.process.*
import javax.swing.*
import java.awt.Color
import java.awt.event.KeyEvent
import java.util.concurrent.TimeUnit

String pluginPath = 'scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'
def onUI = { Closure c -> SwingUtilities.invokeAndWait(c as Runnable) }
def clean = { s -> s == null ? '' : s.toString().replaceAll('<[^>]+>', ' ').replaceAll('&nbsp;', ' ').replaceAll('\\s+', ' ').trim() }
def work = new File('build/test-output/spots-window').absoluteFile; work.deleteDir(); work.mkdirs()

// Nothing may appear on screen. A window that opens all the same is closed at once and fails the test.
def appeared = Collections.synchronizedList([])
java.awt.Toolkit.defaultToolkit.addAWTEventListener({ event ->
    if (event.ID == java.awt.event.WindowEvent.WINDOW_OPENED) { appeared << ('' + event.window); event.window.dispose() }
} as java.awt.event.AWTEventListener, java.awt.AWTEvent.WINDOW_EVENT_MASK)

// One field, 400 x 320, twelve round cells in three rows: the recording of the test drug (30 frames, nothing rises) and the
// ionomycin recording (40 frames, 2 px right and 1 px down; every cell but the last rises from frame 20 on). And another field.
int w = 400, h = 320
List CELLS = (0..<12).collect { int i -> [70 + (i % 4) * 90, 70 + ((int) (i / 4)) * 90] }   // at least 58 px from every edge
def recording = { String title, int frames, int riseFrom, int dx, int dy, long seed, boolean other = false ->
    def random = new Random(seed); def stack = new ImageStack(w, h)
    List where = other ? (0..<12).collect { [30 + new Random(99 + it).nextInt(w - 60), 30 + new Random(7 + it).nextInt(h - 60)] } : CELLS
    (1..frames).each { int f ->
        float[] px = new float[w * h]
        for (int i = 0; i < px.length; i++) px[i] = (float) (300 + 4 * random.nextGaussian())
        where.eachWithIndex { c, int i -> double amp = 40 + (riseFrom > 0 && f >= riseFrom && i != 11 ? 60 : 0)
            for (int y = -20; y <= 20; y++) for (int x = -20; x <= 20; x++) { int xx = (c[0] as int) + dx + x, yy = (c[1] as int) + dy + y; if (xx >= 0 && yy >= 0 && xx < w && yy < h) px[yy * w + xx] += (float) (amp * Math.exp(-(x * x + y * y) / 72d)) } }
        def ip = new ShortProcessor(w, h); for (int i = 0; i < px.length; i++) ip.set(i, (int) Math.round(px[i]))
        stack.addSlice('' + f, ip) }
    new ImagePlus(title, stack)
}
def outline = { List c, int r = 12 -> new OvalRoi((c[0] as int) - r, (c[1] as int) - r, 2 * r, 2 * r) }
def suggestion = { Roi roi, int grade -> def b = roi.getBounds(); [roi: roi, grade: grade, ev: [grade, 452, 0, 0, 5, 0, 0, 0] as double[], cx: (int) b.getCenterX(), cy: (int) b.getCenterY(), edge: false, blind: false] }

RoiManager manager
ij.macro.Interpreter.batchMode = true
Prefs.set('calcium.steps.check_updates', false)
if (new File('/usr/bin/false').canExecute()) Prefs.set('calcium.steps.cellpose_python', '/usr/bin/false')   // Cellpose is never run here
onUI { manager = new RoiManager(false) }
RoiManager.metaClass.constructor = { boolean hidden -> manager }
def start = { ImagePlus imp ->
    Script script = new GroovyShell(getClass().classLoader, new Binding()).parse(new File(pluginPath))
    def loader = script.getClass().classLoader, binding = new Binding([CALCIUM_TEST_GUI: true]); script.setBinding(binding)
    def Start = loader.loadClass('CalciumStartDialog')
    Start.metaClass.static.ask = { List labels, String pre, String folder, String fromDisk = null -> [recording: labels.find { it.contains(':  ' + imp.title + '   (') }, look: false, blind: false, folder: work.path, file: null] }
    def Outlines = loader.loadClass('CalciumOutlines')
    Outlines.metaClass.static.ask = { java.awt.Component parent, String title, String text, List choices -> -1 }
    script.run()
    [hooks: binding.getVariable('hooks'), loader: loader]
}
def measure = { hooks ->
    onUI { hooks.go.doClick() }
    long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(120); boolean busy = true
    while (busy && System.nanoTime() < end) { Thread.sleep(50); onUI { busy = !hooks.go.isEnabled() } }
    assert !busy : 'Measure and save did not finish'
    onUI { }
}
def file = { hooks, String ending -> File dir = hooks.outDir; new File(dir, dir.name + ending) }
def table = { hooks, String ending -> file(hooks, ending).getText('UTF-8').readLines().collect { String line -> line.split(',', -1) as List } }
def findSpots = { hooks ->
    onUI { hooks.spotsBtn.doClick() }
    long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(120); boolean busy = true
    while (busy && System.nanoTime() < end) { Thread.sleep(50); onUI { busy = !hooks.spotsBtn.isEnabled() } }
    assert !busy : 'Finding the spots did not finish'
    onUI { }
}

try {
    // the recording of the test drug comes from a file, so that the chooser can start in its folder
    File drugFile = new File(work, 'dish 1/drug.tif'); drugFile.parentFile.mkdirs()
    IJ.saveAsTiff(recording('drug.tif', 30, 0, 0, 0, 1L), drugFile.path)
    ImagePlus imp = IJ.openImage(drugFile.path); imp.show()
    def a = start(imp); def hooks = a.hooks
    def Spots = a.loader.loadClass('CalciumSpots')
    String askedIn = 'not asked'; ImagePlus next = null
    Spots.chooseFile = { String folder -> askedIn = folder; next == null ? null : '/data/dish 1/' + next.title }
    Spots.open = { String path -> next }
    // outlines: cells 0-3 accepted together; suggestions: one around cells 4 and 5 together (two spots), one on cell 7, one on
    // empty glass that touches the outline of cell 7 (no spot), one on cell 11, which did not rise with ionomycin (no spot);
    // cells 6, 8, 9 and 10 have no outline
    Roi both = new OvalRoi(CELLS[4][0] - 14, CELLS[4][1] - 14, 118, 28)
    Roi glass = new OvalRoi(CELLS[7][0] - 12 - 24, CELLS[7][1] - 12, 24, 24)
    onUI {
        hooks.proposals.addAll(CELLS.take(4).collect { suggestion(outline(it), 1) } + [suggestion(both, 2), suggestion(outline(CELLS[7]), 2), suggestion(glass, 2), suggestion(outline(CELLS[11]), 2)])
        hooks.refresh(true)
        assert hooks.acceptAll() == 4
        assert !hooks.spotsLine.visible && !hooks.spotsRow.visible && hooks.spotsLegend.parent == null : 'Nothing of the spots shows before they are asked for'
        assert !clean(hooks.status.text).contains('Ionomycin') && clean(hooks.hiddenLine.text) == ''
        hooks.spotsBtn.doClick()                                            // the chooser is cancelled: nothing changes
        assert askedIn == drugFile.parentFile.path : 'The chooser starts in the folder of the recording: ' + askedIn
        assert hooks.spots() == null && !hooks.spotsLine.visible && !hooks.spotsRow.visible
    }
    // measured once without spots: these tables must not change when spots are found
    measure(hooks)
    Map before = ['_gray_values_raw.csv', '_background_next_to_each_cell.csv', '_gray_values_background_corrected_native.csv', '_gray_values_background_corrected_for_SimpleCa.csv'].collectEntries { [it, file(hooks, it).bytes] }
    List registryBefore = table(hooks, '_roi_registry.csv')
    assert !file(hooks, '_ionomycin_spots.csv').exists() && registryBefore[0].last() == 'Shape_changed'
    assert !file(hooks, '_what_was_done.txt').text.contains('Ionomycin spots')

    // ---- the spots ----
    next = recording('ionomycin.tif', 40, 20, 2, 1, 2L)
    findSpots(hooks)
    def spots = null
    onUI {
        spots = hooks.spots()
        assert spots != null && spots.refused == null && spots.dx == 2 && spots.dy == 1 && spots.finder
        assert spots.count == 11 && spots.groups == 11 : 'One spot on each cell that rose: ' + spots.count
        assert (0..<11).every { i -> (0..<spots.count).any { Math.hypot(spots.x[it] - CELLS[i][0], spots.y[it] - CELLS[i][1]) <= 2 } } : 'The spots sit on the cells, the shift taken off'
        assert hooks.spotsLine.visible && hooks.spotsRow.visible && hooks.spotsLegend.parent != null && hooks.spotsLegend.on && !hooks.hiddenKinds.contains('spots') : 'The Show switch "ionomycin spots" is in the row and on'
        String line = clean(hooks.spotsLine.text)
        assert line.startsWith('11 ionomycin spots (11 cells: joined spots count once) from ionomycin.tif, frames ') && line.contains('that field sits 2 px right and 1 px down of this one, taken off') && line.contains('say nothing about the test response') : line
        def drawn = hooks.steps.colourPic.getOverlay().toArray()
        assert drawn.count { it.fillColor == Spots.MARK } == 11 && drawn.count { it.fillColor == Color.black } == 11 : 'A pink dot with a black rim on every spot'
        // cells 0-3 hold one each; the outline around cells 4 and 5 holds two; on 7: one; the glass and cell 11: none.
        // In no outline: the spots of cells 6, 8, 9 and 10.
        String status = clean(hooks.status.text)
        assert status.contains('Ionomycin spots: 2 of 8 outlines hold none, 1 two or more; 4 spots lie in no outline') : status
        assert drawn.count { it instanceof OvalRoi && it.strokeColor == Spots.MARK && it.fillColor == null } == 4 : 'A ring around each spot in no outline'
        // moving the mouse over an outline says how many spots it holds
        assert hooks.hoverAt(CELLS[4][0], CELLS[4][1]).contains('Ionomycin spots inside: 2.') && hooks.hoverAt(CELLS[0][0], CELLS[0][1]).endsWith('<br>Ionomycin spots inside: 1.')
        // the switch hides and shows them
        hooks.legendClicked('spots', false)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it.fillColor == Spots.MARK } == 0 && clean(hooks.hiddenLine.text).contains('ionomycin spots')
        hooks.legendClicked('spots', false)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it.fillColor == Spots.MARK } == 11
        // Check one by one: the outlines with no spot or two or more first (both, glass, cell 11), then the others in their rows
        List order = hooks.openItems().collect { it.roi.getBounds() }
        assert order.take(3) as Set == [both.getBounds(), glass.getBounds(), outline(CELLS[11]).getBounds()] as Set && order.size() == 8 : order
        assert order == [both, glass, outline(CELLS[11]), outline(CELLS[0]), outline(CELLS[1]), outline(CELLS[2]), outline(CELLS[3]), outline(CELLS[7])]*.getBounds() : order
        hooks.spotsFirstBox.setSelected(false)
        assert hooks.openItems().collect { it.roi.getBounds() } == [outline(CELLS[0]), both, outline(CELLS[1]), outline(CELLS[2]), glass, outline(CELLS[3]), outline(CELLS[7]), outline(CELLS[11])]*.getBounds() : 'Unticked: the rows of the picture, as before'
        hooks.spotsFirstBox.setSelected(true)
        hooks.checkBtn.doClick()
        String said = clean(hooks.walkLine.text)
        assert said.startsWith('1 of 8.') && said.contains('Ionomycin spots inside: 2.') && said.contains('The 3 outlines with no ionomycin spot or with two or more come first.') : said
        assert hooks.walk() != null && hooks.walk().shape.getBounds() == both.getBounds() : 'The walk starts with a doubtful outline'
        assert !hooks.nextSpotBtn.enabled && !hooks.spotsBtn.enabled : 'Next spot and the spots button wait while checking'
        assert hooks.walkKey(KeyEvent.VK_ESCAPE, true); hooks.walkKey(KeyEvent.VK_ESCAPE, false)
        assert hooks.walk() == null && hooks.nextSpotBtn.enabled
        // Next spot in no outline: each of the four in turn, then the picture as it was
        List seen = (1..4).collect { hooks.nextSpotBtn.doClick(); clean(hooks.spotsLine.text) }
        assert seen.every { it.contains(' of 4 in no outline') && it.contains('ringed, at x ') } && seen.collect { it.find(/Spot (\d) of/) { m, n -> n } } == ['1', '2', '3', '4'] : seen
        assert seen.collect { def at = (it =~ /at x (\d+), y (\d+)/); [at[0][1] as int, at[0][2] as int] } == [CELLS[6], CELLS[10], CELLS[9], CELLS[8]] : 'In the order of Check one by one: rows of 200 px, left to right, then right to left'
        hooks.nextSpotBtn.doClick()
        assert clean(hooks.spotsLine.text).startsWith('That was the last of the 4 spots in no outline')
        // the join proposals (not on a key): the glass touches the outline on cell 7, which holds a spot
        List joins = hooks.spotJoins()
        assert joins.size() == 1 && joins[0].empty.getBounds() == glass.getBounds() && joins[0].full.getBounds() == outline(CELLS[7]).getBounds() : joins.collect { [it.empty.getBounds(), it.full.getBounds()] }
        assert hooks.proposals.size() == 8 && manager.getCount() == 4 : 'Nothing was added, removed or joined because of the spots'
    }
    println 'PASS: the spots are found and shown (Show switch on), counted in the status line, doubtful outlines come first in Check one by one, Next spot in no outline visits each, a join is proposed, nothing is changed'

    // another field: refused with the reason, and the spots there were stay
    next = recording('other.tif', 40, 20, 0, 0, 3L, true)
    findSpots(hooks)
    onUI {
        String line = clean(hooks.spotsLine.text)
        assert line.startsWith('No spots from other.tif: its first 10 frames do not show the same field as this recording') && line.endsWith('The spots from ionomycin.tif stay.') : line
        assert hooks.spots().is(spots)
    }
    // too little memory to open the second recording: said in plain words, and the spots there were stay
    Spots.open = { String path -> throw new OutOfMemoryError('Java heap space') }
    findSpots(hooks)
    onUI {
        String line = clean(hooks.spotsLine.text).replace('&gt;', '>').replace('&amp;', '&')
        assert line.startsWith('No spots from other.tif: Fiji has too little memory to open it beside this recording (') && line.contains(' MB; Edit > Options > Memory & Threads).') && line.endsWith('The spots from ionomycin.tif stay.') : line
        assert hooks.spots().is(spots) && hooks.spotsBtn.enabled
    }
    Spots.open = { String path -> next }
    println 'PASS: a recording of another field is refused with its reason, and one Fiji has too little memory for is named so; the spots there were stay'

    // ---- Measure and save with the spots ----
    measure(hooks)
    before.each { String ending, byte[] bytes -> assert Arrays.equals(file(hooks, ending).bytes, bytes) : ending + ' changed with the spots' }
    List registry = table(hooks, '_roi_registry.csv')
    assert registry[0] == registryBefore[0] + ['Ionomycin_spots'] && registry.drop(1).collect { it.dropRight(1) } == registryBefore.drop(1) : 'The registry only gains its last column'
    assert registry.drop(1).collect { it.last() } == ['1', '1', '1', '1']
    List rows = table(hooks, '_ionomycin_spots.csv')
    assert rows[0] == ['Spot', 'x', 'y', 'score', 'joined_with'] && rows.size() == 12 && rows.drop(1).every { it[4] == '' }
    String record = file(hooks, '_what_was_done.txt').text
    assert record.contains('Ionomycin spots: 11 spots from ionomycin.tif (40 frames)') && record.contains('Ionomycin spots in the measured cells: 0 of the 4 cells hold no spot and 0 hold two or more (joined spots count once); 7 spots lie in no cell') && record.contains('say nothing about the test response') : record.readLines().findAll { it.startsWith('Ionomycin') }
    // measured again after the spots are gone (a new start of the plugin has none): the list would no longer belong to the tables
    println 'PASS: Measure and save writes the spots and their count in each cell; for the same outlines the raw, background and corrected tables are byte for byte the same'
    assert appeared.isEmpty() : 'A window appeared: ' + appeared
    onUI { hooks.changeRecording(0) }
} catch (Throwable t) {
    t.printStackTrace()
    System.exit(1)
}
System.exit(0)
