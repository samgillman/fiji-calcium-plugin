// Ionomycin spots in the plugin window: the button (the chooser starts in the recording's folder), the Show switch "ionomycin
// spots" (on once there are spots), the marks on the picture, the counts in the status line (suggestions hidden by their Show
// switch left out, as Check one by one leaves them out), Check one by one with the doubtful outlines first, Next spot in no
// outline (the strongest first, numbered on when a cell is drawn), the join proposals, recordings that are refused (another
// field, the recording itself, too little memory), spots from the frames that rose most (doubtful-first off), what Measure and
// save writes, and a later measurement without spots (the earlier list removed, and said). A spot in a suggestion left out at
// the edge is counted apart and skipped by Next spot; one near the edge is said to be so. Check one by one waits while the spots
// are found, and a join taken with P is recorded as such. While cells are chosen blind the
// button asks first, and the spots end blind choosing: cells added afterwards are not counted as blind, in this sitting and
// in the next one. For the same outlines the raw, background and corrected tables are the same with and without spots, and
// the registry only gains its last column. Driven through the whole plugin on small synthetic recordings; no window is shown.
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
def recording = { String title, int frames, int riseFrom, int dx, int dy, long seed, boolean other = false, Collection risers = (0..10) ->
    def random = new Random(seed); def stack = new ImageStack(w, h)
    List where = other ? (0..<12).collect { [30 + new Random(99 + it).nextInt(w - 60), 30 + new Random(7 + it).nextInt(h - 60)] } : CELLS
    (1..frames).each { int f ->
        float[] px = new float[w * h]
        for (int i = 0; i < px.length; i++) px[i] = (float) (300 + 4 * random.nextGaussian())
        where.eachWithIndex { c, int i -> double amp = 40 + (riseFrom > 0 && f >= riseFrom && i in risers ? 60 : 0)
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
List asked = []                 // the questions the plugin asked, and the answer the test gives (null: the window is closed)
Closure answer = { String title, String text -> null }
def start = { ImagePlus imp, boolean blind = false ->
    Script script = new GroovyShell(getClass().classLoader, new Binding()).parse(new File(pluginPath))
    def loader = script.getClass().classLoader, binding = new Binding([CALCIUM_TEST_GUI: true]); script.setBinding(binding)
    def Start = loader.loadClass('CalciumStartDialog')
    Start.metaClass.static.ask = { List labels, String pre, String folder, String fromDisk = null -> [recording: labels.find { it.contains(':  ' + imp.title + '   (') }, look: false, blind: blind, folder: work.path, file: null] }
    Start.metaClass.static.askBlindFrames = { def steps -> [1, 10] as int[] }
    def Outlines = loader.loadClass('CalciumOutlines')
    Outlines.metaClass.static.ask = { java.awt.Component parent, String title, String text, List choices -> asked << [title: title, text: text]; String said = answer(title, text); said == null ? -1 : choices.indexOf(said) }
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
    String askedIn = 'not asked'; ImagePlus next = null; String chosenPath = null
    Spots.chooseFile = { String folder -> askedIn = folder; chosenPath ?: (next == null ? null : '/data/dish 1/' + next.title) }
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
        assert asked.isEmpty() && hooks.spotsSeen() != null && !hooks.spotsEndedBlind() : 'Not choosing blind: nothing is asked, and nothing about blind choosing changes'
        assert hooks.spotsFirstBox.selected : 'The spots mark most outlines: doubtful outlines first'
        String line = clean(hooks.spotsLine.text)
        assert line.startsWith('11 ionomycin spots (11 after joining two spots of one cell) from ionomycin.tif, frames ') && line.contains('that field sits 2 px right and 1 px down of this one, taken off') : line
        assert line.contains('Whether a cell rose there can go with its response to the test drug. Nothing changes because of them.') && !line.contains('say nothing') && !line.contains('response finder found no response') : line
        def drawn = hooks.steps.colourPic.getOverlay().toArray()
        assert drawn.count { it.fillColor == Spots.MARK } == 11 && drawn.count { it.fillColor == Color.black } == 11 : 'A pink dot with a black rim on every spot'
        // cells 0-3 hold one each; the outline around cells 4 and 5 holds two; on 7: one; the glass and cell 11: none.
        // In no outline: the spots of cells 6, 8, 9 and 10.
        String status = clean(hooks.status.text)
        assert status.contains('Ionomycin spots (joined spots count once): 2 of 8 outlines hold none, 1 two or more; 4 lie in no outline') : status
        assert drawn.count { it instanceof OvalRoi && it.strokeColor == Spots.MARK && it.fillColor == null } == 4 : 'A ring around each spot in no outline'
        // suggestions hidden by their Show switch count as Check one by one counts them: not at all (the unsure ones here)
        hooks.legendClicked('g2', false)
        assert clean(hooks.status.text).contains('Ionomycin spots (joined spots count once): 0 of 4 outlines hold none, 0 two or more; 7 lie in no outline') : clean(hooks.status.text)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it instanceof OvalRoi && it.strokeColor == Spots.MARK && it.fillColor == null } == 7 && hooks.openItems().size() == 4
        hooks.legendClicked('g2', false)
        assert clean(hooks.status.text).contains('2 of 8 outlines hold none')
        // moving the mouse over an outline says how many spots it holds
        assert hooks.hoverAt(CELLS[4][0], CELLS[4][1]).contains('Ionomycin spots inside: 2.') && hooks.hoverAt(CELLS[0][0], CELLS[0][1]).endsWith('<br>Ionomycin spots inside: 1.')
        // the switch hides and shows them
        hooks.legendClicked('spots', false)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it.fillColor == Spots.MARK } == 0 && clean(hooks.hiddenLine.text).contains('ionomycin spots')
        hooks.legendClicked('spots', false)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it.fillColor == Spots.MARK } == 11
        // ---- the row of Show switches fits the window with "ionomycin spots" in it ----
        // Seen in Fiji on 18 Dec 2026: three fixed columns, each as wide as "ionomycin spots", made that row 44 px wider than the
        // window at the width it opens with, so the whole window scrolled sideways and its sentences ran past the right edge.
        // The switches now take as many columns as fit: three at most, fewer for a long name or a narrow window.
        def LegendLayout = hooks.legend.layout.getClass(); assert LegendLayout.simpleName == 'CalciumLegendLayout'
        assert LegendLayout.columns(320, 100) == 3 && LegendLayout.columns(319, 100) == 2 && LegendLayout.columns(210, 100) == 2 && LegendLayout.columns(209, 100) == 1
        assert LegendLayout.columns(50, 100) == 1 && LegendLayout.columns(5000, 100) == 3 && LegendLayout.columns(0, 0) == 3 : 'Three columns at most, one at least'
        def pane = SwingUtilities.getAncestorOfClass(JScrollPane, hooks.root) as JScrollPane
        def forget, lay
        forget = { java.awt.Component c -> c.invalidate(); if (c instanceof java.awt.Container) (c as java.awt.Container).components.each { forget(it) } }
        lay = { java.awt.Component c -> if (c instanceof java.awt.Container) { (c as java.awt.Container).doLayout(); (c as java.awt.Container).components.each { lay(it) } } }
        def layOut = { int wideTo, int tallTo -> hooks.frame.setSize(wideTo, tallTo); 4.times { forget(hooks.frame); lay(hooks.frame) } }
        def switchesWhole = { String when ->
            List shown = hooks.legend.components.findAll { it.visible }
            assert shown.contains(hooks.spotsLegend) && shown.size() >= 7 : when
            int widest = shown.collect { it.preferredSize.width as int }.max(), cols = shown.collect { it.x }.unique().size(), rows = shown.collect { it.y }.unique().size()
            assert cols == LegendLayout.columns(hooks.legend.width as int, widest) && cols >= 1 && cols <= 3 && rows == Math.ceil(shown.size() / (double) cols) as int : when + ': ' + cols + ' columns, ' + rows + ' rows'
            assert shown.every { it.width >= it.preferredSize.width && it.x >= 0 && it.x + it.width <= hooks.legend.width && it.y >= 0 && it.y + it.height <= hooks.legend.height } : when + ': every switch whole and inside the row'
            assert (0..<shown.size()).every { one -> (0..<one).every { other -> !shown[one].bounds.intersects(shown[other].bounds) } } : when + ': no switch over another'
            assert hooks.legend.height == rows * shown.collect { it.preferredSize.height as int }.max() : when + ': the row is as tall as its switches'
            cols
        }
        def sideways = { -> 'the widest row asks for ' + hooks.root.preferredSize.width + ' px, the window shows ' + pane.viewport.width + ' px' }
        int openingWide = hooks.frame.width, openingTall = hooks.frame.height
        layOut(openingWide, 420)                                             // the width it opens with, too short for its contents
        assert pane.verticalScrollBar.visible : 'Too short for its contents: the bar at the side is there and takes its width'
        assert !pane.horizontalScrollBar.visible && hooks.root.width == pane.viewport.width && hooks.root.preferredSize.width <= pane.viewport.width : 'The window scrolls sideways with the spots shown: ' + sideways()
        int colsOpening = switchesWhole('At the opening width')
        layOut(1000, 420)                                                    // a wide window: three columns again, one row fewer
        assert switchesWhole('In a wide window') == 3 && !pane.horizontalScrollBar.visible
        // The narrowest window that shows every row of controls whole: as wide as the widest row asks for, plus what the window puts
        // around the rows (the bar at the side and, on Windows, the frame's own borders: 16 px that the first form of this check
        // left out, so it set the window 16 px too narrow there). Narrower than that, the window scrolls sideways by design.
        int aroundRows = (hooks.frame.width as int) - (pane.viewport.width as int)
        def theShowRow = hooks.legend.parent
        int rowsWide = hooks.root.preferredSize.width as int
        theShowRow.setVisible(false); forget(hooks.frame); int rowsWideWithout = hooks.root.preferredSize.width as int
        theShowRow.setVisible(true); forget(hooks.frame)
        assert (hooks.root.preferredSize.width as int) == rowsWide && rowsWide == rowsWideWithout : 'The Show row makes the window wider: the rows ask for ' + rowsWide + ' px with it and ' + rowsWideWithout + ' px without'
        int least = rowsWide + aroundRows
        layOut(least, 420)
        assert !pane.horizontalScrollBar.visible && hooks.root.preferredSize.width <= pane.viewport.width : 'At its least width the window scrolls sideways: ' + sideways() + ' (frame ' + least + ' px, ' + aroundRows + ' px around the rows)'
        int colsLeast = switchesWhole('At the least width')
        assert colsLeast <= colsOpening && least <= openingWide : 'The switches do not make the window wider than it opens: ' + least + ' px against ' + openingWide
        println 'Show switches with "ionomycin spots": ' + colsOpening + ' columns at the opening width of ' + openingWide + ' px, 3 in a wide window, ' + colsLeast + ' at the least width of ' + least + ' px'
        layOut(openingWide, openingTall)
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
        // Next spot in no outline: each of the four in turn, the strongest first, then the picture as it was. A cell drawn around
        // the first one does not start the count again.
        def scoreAt = { List c -> spots.score[(0..<spots.count).find { Math.hypot(spots.x[it] - c[0], spots.y[it] - c[1]) <= 2 }] }
        List strongest = [CELLS[6], CELLS[8], CELLS[9], CELLS[10]].sort { p, q -> scoreAt(q) <=> scoreAt(p) }
        List seen = []
        hooks.nextSpotBtn.doClick(); seen << clean(hooks.spotsLine.text)
        assert seen[0].startsWith('Spot 1 of 4 in no outline (the strongest first), ringed, at x ') && seen[0].contains('There are 4 spots in no outline and 8 outlines. On a dim recording many spots in no outline are not cells') : seen[0]
        hooks.steps.colourPic.setRoi(outline(strongest[0], 16)); hooks.addBtn.doClick()     // a cell drawn there
        assert manager.getCount() == 5 && clean(hooks.status.text).contains('3 lie in no outline')
        (2..4).each { hooks.nextSpotBtn.doClick(); seen << clean(hooks.spotsLine.text) }
        assert seen.collect { it.find(/Spot (\d) of (\d)/) { m, k, n -> k + '/' + n } } == ['1/4', '2/4', '3/4', '4/4'] : seen
        assert seen.collect { def at = (it =~ /at x (\d+), y (\d+)/); [at[0][1] as int, at[0][2] as int] } == strongest : 'The strongest first: ' + seen
        hooks.nextSpotBtn.doClick()
        assert clean(hooks.spotsLine.text).startsWith('That was the last of the 4 spots in no outline')
        hooks.undoBtn.doClick()                                                              // the drawn cell is taken back
        assert manager.getCount() == 4 && clean(hooks.status.text).contains('4 lie in no outline')
        // the join proposals (not on a key): the glass touches the outline on cell 7, which holds a spot
        List joins = hooks.spotJoins()
        assert joins.size() == 1 && joins[0].empty.getBounds() == glass.getBounds() && joins[0].full.getBounds() == outline(CELLS[7]).getBounds() : joins.collect { [it.empty.getBounds(), it.full.getBounds()] }
        assert hooks.proposals.size() == 8 && manager.getCount() == 4 : 'Nothing was added, removed or joined because of the spots'
        // a spot in a suggestion left out at the edge (the edge box ticked) lies in no outline on offer, but a cell drawn there
        // would be left out too: the status line counts it apart, it gets no ring, and Next spot skips it
        Map atEdge = suggestion(outline(CELLS[10]), 1) + [edge: true]
        hooks.proposals.add(atEdge); hooks.refresh(true)
        assert hooks.edgeBox.selected && clean(hooks.status.text).contains('2 of 8 outlines hold none, 1 two or more; 3 lie in no outline, 1 more in a suggestion left out at the edge') : clean(hooks.status.text)
        assert hooks.steps.colourPic.getOverlay().toArray().count { it instanceof OvalRoi && it.strokeColor == Spots.MARK && it.fillColor == null } == 3 : 'No ring around the spot in the suggestion left out'
        // and a spot closer to the edge than the margin and a cell's reach is said to be so (the reach raised to 40 px here: the
        // spots on cells 8 and 9 lie 70 px from the bottom edge)
        Spots.CELL_REACH = 40
        List edgeSeen = (1..3).collect { hooks.nextSpotBtn.doClick(); clean(hooks.spotsLine.text) }
        Spots.CELL_REACH = 24
        assert edgeSeen[0].startsWith('Spot 1 of 3 in no outline') && edgeSeen[0].contains('There are 3 spots in no outline and 8 outlines; the spot in a suggestion left out at the edge is skipped. On a dim recording') : edgeSeen[0]
        List edgeAt = edgeSeen.collect { def at = (it =~ /at x (\d+), y (\d+)/); [at[0][1] as int, at[0][2] as int] }
        assert edgeAt as Set == [CELLS[6], CELLS[8], CELLS[9]] as Set : 'The spot in the suggestion left out is skipped: ' + edgeAt
        String nearNote = " It lies 70 px from the picture's edge: a cell drawn there is left out if it comes within 40 px of the edge (the edge box is ticked)."
        edgeSeen.eachWithIndex { String visit, int i -> assert visit.contains(nearNote) == (edgeAt[i] in [CELLS[8], CELLS[9]]) && (edgeAt[i] != CELLS[6] || !visit.contains("It lies")) : visit }
        hooks.nextSpotBtn.doClick()
        assert clean(hooks.spotsLine.text).startsWith('That was the last of the 3 spots in no outline') : clean(hooks.spotsLine.text)
        // the box unticked: the suggestion is on offer, and its spot lies in it
        hooks.edgeBox.doClick()
        assert !hooks.edgeBox.selected && clean(hooks.status.text).contains('2 of 9 outlines hold none, 1 two or more; 3 lie in no outline') && !clean(hooks.status.text).contains('left out at the edge') : clean(hooks.status.text)
        hooks.edgeBox.doClick(); hooks.proposals.remove(atEdge); hooks.refresh(true)
        assert hooks.edgeBox.selected && clean(hooks.status.text).contains('2 of 8 outlines hold none, 1 two or more; 4 lie in no outline') && !clean(hooks.status.text).contains('left out at the edge') : clean(hooks.status.text)
    }
    println 'PASS: the spots are found and shown (Show switch on), counted in the status line, doubtful outlines come first in Check one by one, Next spot in no outline visits each, a join is proposed, nothing is changed; a spot in a suggestion left out at the edge is counted apart and skipped, and one near the edge is said to be so'

    // another field: refused with the reason, and the spots there were stay
    next = recording('other.tif', 40, 20, 0, 0, 3L, true)
    findSpots(hooks)
    onUI {
        String line = clean(hooks.spotsLine.text)
        assert line.startsWith('No spots from other.tif: its first 10 frames do not show the same field as this recording') && line.endsWith('The spots from ionomycin.tif stay.') : line
        assert hooks.spots().is(spots) && hooks.checkBtn.enabled : 'Refused: Check one by one can be pressed again'
    }
    // the recording the cells are chosen on, chosen as its own ionomycin recording: refused before it is opened
    chosenPath = drugFile.path
    findSpots(hooks)
    onUI {
        String line = clean(hooks.spotsLine.text)
        assert line == 'No spots from drug.tif: it is this recording itself, so its spots would show the response to the test drug; choose the ionomycin (or KCl) recording of the same field. The spots from ionomycin.tif stay.' : line
        assert hooks.spots().is(spots)
    }
    chosenPath = null
    // too little memory to open the second recording: said in plain words, and the spots there were stay
    Spots.open = { String path -> throw new OutOfMemoryError('Java heap space') }
    findSpots(hooks)
    onUI {
        String line = clean(hooks.spotsLine.text).replace('&gt;', '>').replace('&amp;', '&')
        assert line.startsWith('No spots from other.tif: Fiji has too little memory to open it beside this recording (') && line.contains(' MB; Edit > Options > Memory & Threads).') && line.endsWith('The spots from ionomycin.tif stay.') : line
        assert hooks.spots().is(spots) && hooks.spotsBtn.enabled && hooks.checkBtn.enabled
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
    assert record.contains('Ionomycin spots: 11 spots from ionomycin.tif (40 frames)') && record.contains('Ionomycin spots in the measured cells (joined spots count once): 0 of the 4 cells hold none and 0 two or more; 7 lie in no cell') && record.contains('can go with its response to the test drug') && !record.contains('say nothing') &&
        record.contains('No cell was added or removed because of them, and no cell holds a join they proposed. The spots: drug_ionomycin_spots.csv') : record.readLines().findAll { it.startsWith('Ionomycin') }
    assert record.readLines().any { it.startsWith('Ionomycin spots were shown while the cells were chosen: first at ') && it.contains(', with 4 outlines held then.') && !it.contains('ended blind choosing') } : record.readLines().findAll { it.startsWith('Ionomycin') }
    println 'PASS: Measure and save writes the spots and their count in each cell; for the same outlines the raw, background and corrected tables are byte for byte the same'

    // spots from the frames that rose most (its response finder finds no response: only two cells rise): said in the window,
    // and doubtful outlines do not come first; spots that the response finder found tick it again
    next = recording('few.tif', 40, 20, 2, 1, 4L, false, [0, 7])
    findSpots(hooks)
    onUI {
        def few = hooks.spots(); String line = clean(hooks.spotsLine.text)
        assert few != null && !few.finder && few.count == 2 && !hooks.spotsFirstBox.selected : [few?.finder, few?.count]
        assert line.contains('Its response finder found no response there (') && line.contains('): these are the places that rose most in frames ' + few.first + '-' + few.last + ', so many cells may have no spot. "Check doubtful outlines first" is off.') : line
        assert hooks.openItems().collect { it.roi.getBounds() } == [outline(CELLS[0]), both, outline(CELLS[1]), outline(CELLS[2]), glass, outline(CELLS[3]), outline(CELLS[7]), outline(CELLS[11])]*.getBounds() : 'Unticked: the rows of the picture'
    }
    next = recording('ionomycin.tif', 40, 20, 2, 1, 2L)
    findSpots(hooks)
    onUI { assert hooks.spots().count == 11 && hooks.spotsFirstBox.selected }

    // a later start of the plugin on this recording has no spots: Measure and save removes the earlier list, and says so
    onUI { hooks.changeRecording(0) }
    def later = start(imp).hooks
    onUI {
        later.proposals.addAll(CELLS.take(4).collect { suggestion(outline(it), 1) }); later.refresh(true)
        assert later.acceptAll() == 4 && later.spots() == null && later.spotsSeen() == null
    }
    measure(later)
    assert !file(later, '_ionomycin_spots.csv').exists() : 'The list of an earlier measurement no longer belongs to the tables'
    assert table(later, '_roi_registry.csv')[0].last() == 'Shape_changed' : 'No Ionomycin_spots column without spots'
    before.each { String ending, byte[] bytes -> assert Arrays.equals(file(later, ending).bytes, bytes) : ending + ' changed' }
    List lines = file(later, '_what_was_done.txt').text.readLines().findAll { it.startsWith('Ionomycin') }
    assert lines == ['Ionomycin spots: none in this measurement, so drug_ionomycin_spots.csv of the earlier measurement was removed, and drug_roi_registry.csv has no Ionomycin_spots column. Press "Spots from the ionomycin recording…" again before measuring to keep them.'] : lines
    onUI { assert clean(later.result.text).contains('The ionomycin spots of the earlier measurement were removed: this measurement has none.') : clean(later.result.text) }
    println 'PASS: spots from the frames that rose most say so and leave doubtful-first off; the recording itself is refused; a later measurement without spots removes the earlier list and says so'
    onUI { later.changeRecording(0) }

    // ---- choosing blind: asked first; the spots end blind choosing, in this sitting and in the next one ----
    File blindFile = new File(work, 'dish 2/blind.tif'); blindFile.parentFile.mkdirs()
    IJ.saveAsTiff(recording('blind.tif', 30, 0, 0, 0, 5L), blindFile.path)
    ImagePlus blindImp = IJ.openImage(blindFile.path); blindImp.show()
    def third = start(blindImp, true); def blind = third.hooks
    def BlindSpots = third.loader.loadClass('CalciumSpots')
    BlindSpots.chooseFile = { String folder -> '/data/dish 2/ionomycin.tif' }
    BlindSpots.open = { String path -> recording('ionomycin.tif', 40, 20, 2, 1, 6L) }
    onUI {
        assert blind.steps.blind && !blind.responseSeen()
        blind.proposals.addAll(CELLS.take(4).collect { suggestion(outline(it), 1) + [blind: true] }); blind.refresh(true)
        assert blind.acceptAll() == 4
    }
    asked.clear(); answer = { String title, String text -> 'Cancel' }
    onUI { blind.spotsBtn.doClick() }
    onUI { assert asked.size() == 1 && asked[0].title == 'Spots from the ionomycin recording' && asked[0].text.startsWith('You are choosing cells blind. Whether a cell rose in the ionomycin recording can go with its response to the test drug') && asked[0].text.contains('Showing the spots therefore ends blind choosing') : asked
        assert blind.spots() == null && blind.spotsSeen() == null : 'Cancelled: nothing is shown and blind choosing goes on' }
    answer = { String title, String text -> 'Show the spots' }
    findSpots(blind)
    onUI {
        assert blind.spots() != null && blind.spotsEndedBlind() && !blind.responseSeen() && blind.steps.blind : 'The spots end blind choosing; the picture stays blind and the response is not shown'
        assert clean(blind.spotsLine.text).contains('Whether a cell rose there can go with its response to the test drug, so cells added or reshaped since they were shown are not counted as chosen blind.') : clean(blind.spotsLine.text)
        assert blind.basisFor(blind.cellRois()) == blind.steps.blindBasis() : 'The cells held then are still chosen blind'
        blind.steps.colourPic.setRoi(outline(CELLS[5], 14)); blind.addBtn.doClick()            // a cell drawn after the spots were shown
        assert blind.basisFor(blind.cellRois()) == 'Picture of frames 1-10 (before the response), not blind: the ionomycin spots had been shown before these outlines were final' : blind.basisFor(blind.cellRois())
        blind.writeProgress()
    }
    measure(blind)
    record = file(blind, '_what_was_done.txt').text
    assert record.contains('Chosen blind or later: 4 of the 5 cells were chosen blind on frames 1-10 and are unchanged since; 1 were added or reshaped after the ionomycin spots, the response or all frames were shown') : record.readLines().findAll { it.contains('blind') }
    assert record.readLines().any { it.startsWith('Ionomycin spots were shown while the cells were chosen: first at ') && it.contains('with 4 outlines held then. Showing them ended blind choosing') } : record.readLines().findAll { it.startsWith('Ionomycin') }
    def Csv = third.loader.loadClass('CalciumCsv')          // its texts hold commas: read as CSV
    List blindRegistry = Csv.read(file(blind, '_roi_registry.csv')); int basis = blindRegistry[0].indexOf('Selection_basis')
    assert blindRegistry.drop(1).count { it[basis] == 'Before the response, blind (frames 1-10)' } == 4 && blindRegistry.drop(1).count { it[basis] == 'Added after the ionomycin spots, the response or all frames were shown (blind frames 1-10)' } == 1 : blindRegistry.collect { it[basis] }
    List progress = Csv.read(blind.progressCsv)
    assert progress[0].last() == 'Spots_shown' && progress.drop(1).every { it.last() == 'true' } : progress[0]
    // the next sitting continues these cells: the spots were seen, so nothing added there is blind
    onUI { blind.changeRecording(0) }
    def next2 = start(blindImp, true).hooks
    onUI {
        next2.resumeBtn.doClick()
        assert manager.getCount() == 5 && next2.spotsSeen() != null && next2.spotsEndedBlind() && clean(next2.editHint.text).contains('The ionomycin spots had been shown in that sitting') : clean(next2.editHint.text)
        next2.steps.colourPic.setRoi(outline(CELLS[6], 14)); next2.addBtn.doClick()
    }
    measure(next2)
    record = file(next2, '_what_was_done.txt').text
    assert record.contains('Chosen blind or later: 4 of the 6 cells were chosen blind on frames 1-10 and are unchanged since; 2 were added or reshaped after the ionomycin spots, the response or all frames were shown') : record.readLines().findAll { it.contains('blind') }
    assert record.readLines().any { it.startsWith('Ionomycin spots were shown while the cells were chosen: first in the sitting saved ') && !it.contains('outlines held then') && it.contains('. Showing them ended blind choosing') } : record.readLines().findAll { it.startsWith('Ionomycin') }
    println 'PASS: while choosing blind the spots are asked for first; shown, they end blind choosing: cells added afterwards, in this sitting and the next, are recorded as chosen after them'
    onUI { next2.changeRecording(0) }

    // ---- Check one by one: the proposed join is named, and only P joins it ----
    // The glass (no spot) touches the outline on cell 7 (one spot): the walk names that neighbour and draws it dashed pink; P
    // joins the two as one step of Undo; N and K leave them apart. Without spots there is no P button and P joins nothing.
    asked.clear(); answer = { String title, String text -> null }
    def fourth = start(imp); def walker = fourth.hooks
    def WalkSpots = fourth.loader.loadClass('CalciumSpots')
    WalkSpots.chooseFile = { String folder -> '/data/dish 1/ionomycin.tif' }
    WalkSpots.open = { String path -> recording('ionomycin.tif', 40, 20, 2, 1, 2L) }
    def press = { int key -> assert walker.walkKey(key, true); walker.walkKey(key, false) }
    def cellOn = { List c -> walker.cellRois().find { it.contains(c[0] as int, c[1] as int) } }
    def dashedPink = { -> walker.steps.colourPic.getOverlay().toArray().findAll { it.strokeColor == WalkSpots.MARK && it.fillColor == null && it.stroke?.dashArray != null } }
    List glassAt = [CELLS[7][0] - 24, CELLS[7][1]]
    onUI {
        walker.proposals.addAll(CELLS.take(4).collect { suggestion(outline(it), 1) } + [suggestion(both, 2), suggestion(outline(CELLS[7]), 2), suggestion(glass, 2), suggestion(outline(CELLS[11]), 2)])
        walker.refresh(true)
        assert walker.acceptAll() == 4
        walker.checkBtn.doClick()
        assert walker.walk() != null && !walker.proposedBtn.visible && walker.walk().proposal == null : 'No spots: no P button'
        while (walker.walk().shape.getBounds() != glass.getBounds()) press(KeyEvent.VK_S)
        assert !clean(walker.walkLine.text).contains('Proposed join') && dashedPink().isEmpty()
        press(KeyEvent.VK_P)
        assert clean(walker.walkLine.text).contains('P joins as the ionomycin spots propose, and there are no spots.') && manager.getCount() == 4 : clean(walker.walkLine.text)
        walker.stopCheckBtn.doClick()
    }
    // while the spots are found Check one by one waits (they would arrive in the middle of the walk); once found, it can be pressed
    def opening = new java.util.concurrent.CountDownLatch(1), goOn = new java.util.concurrent.CountDownLatch(1)
    WalkSpots.open = { String path -> opening.countDown(); goOn.await(60, TimeUnit.SECONDS); recording('ionomycin.tif', 40, 20, 2, 1, 2L) }
    onUI { walker.spotsBtn.doClick() }
    assert opening.await(60, TimeUnit.SECONDS) : 'The ionomycin recording was not opened'
    onUI {
        assert !walker.checkBtn.enabled && !walker.spotsBtn.enabled : 'Check one by one waits while the spots are found'
        walker.refresh(true); walker.checkBtn.doClick()
        assert !walker.checkBtn.enabled && walker.walk() == null : 'Nothing starts the walk meanwhile'
    }
    goOn.countDown()
    long finding = System.nanoTime() + TimeUnit.SECONDS.toNanos(120); boolean waiting = true
    while (waiting && System.nanoTime() < finding) { Thread.sleep(50); onUI { waiting = !walker.spotsBtn.isEnabled() } }
    assert !waiting : 'Finding the spots did not finish'
    onUI { assert walker.spots() != null && walker.checkBtn.enabled : 'Found: Check one by one can be pressed again' }
    WalkSpots.open = { String path -> recording('ionomycin.tif', 40, 20, 2, 1, 2L) }
    // the narrowest the window can be (its card's least width): Join as proposed (P) fits the row it is in
    def narrowest = { int least = 0; onUI { def find; find = { java.awt.Container c -> c.getComponents().each { if (it instanceof JScrollPane && least == 0) { it.validate(); least = it.getViewport().getView().getMinimumSize().width as int }; if (it instanceof java.awt.Container) find(it) } }; find(walker.frame.getContentPane()) }; least }
    int spotsWide = narrowest()
    onUI { walker.checkBtn.doClick() }
    int walkingWide = narrowest()
    onUI { walker.proposedBtn.visible = false }; int walkingWithoutP = narrowest(); onUI { walker.proposedBtn.visible = true }
    println 'Narrowest window: ' + spotsWide + ' px with the spots shown; ' + walkingWide + ' px checking one by one with Join as proposed (P), ' + walkingWithoutP + ' px without it'
    assert walkingWide <= spotsWide : 'Join as proposed (P) makes the window wider: ' + walkingWide + ' instead of ' + spotsWide
    // On Windows (18 Dec 2026) the row Skip, Back, Stop checking, Join as proposed (P) asked for 485 px where no other row asks for more
    // than 462; with the fonts of Linux and macOS it happened to fit. The button has a line of its own, whatever the fonts.
    onUI { assert walker.proposedBtn.parent.visible && walker.proposedBtn.parent.components.toList() == [walker.proposedBtn] : 'Join as proposed (P) has a line of its own' }
    onUI {
        assert walker.spots() != null && walker.spots().count == 11
        assert walker.proposedBtn.visible && walker.walk().shape.getBounds() == both.getBounds() : 'Doubtful outlines first: the outline with two spots'
        assert !walker.proposedBtn.enabled && walker.walk().proposal == null && !clean(walker.walkLine.text).contains('Proposed join') : 'Two spots inside: nothing is proposed'
        press(KeyEvent.VK_P)
        assert clean(walker.walkLine.text).contains('Nothing is proposed to join with this outline') && manager.getCount() == 4 && walker.walk().shape.getBounds() == both.getBounds()
        press(KeyEvent.VK_S)
        assert walker.walk().shape.getBounds() == glass.getBounds()
        String said = clean(walker.walkLine.text)
        assert said.contains('Ionomycin spots inside: 0. Proposed join: it touches one outline that holds a spot, the suggestion graded unsure, to its right (dashed pink). P joins the two; K, N, R or S leaves them apart (a weak hint: on 14 Dec 2026 Pro 2 capsaicin, of the 8 proposals on the plugin\'s suggestions 1 joined two pieces of one cell and 5 would have joined two cells).') : said
        assert walker.proposedBtn.enabled && clean(walker.nextLine.text).contains('P joins it with the dashed pink one') : clean(walker.nextLine.text)
        assert dashedPink()*.getBounds() == [outline(CELLS[7]).getBounds()] : 'The proposed neighbour, drawn dashed pink'
        // N: the glass is not a cell, and the outline on cell 7 stays a suggestion
        press(KeyEvent.VK_N)
        assert manager.getCount() == 4 && walker.refused.size() == 1 && walker.openItems().any { it.roi.getBounds() == outline(CELLS[7]).getBounds() } && dashedPink().isEmpty()
        walker.undoBtn.doClick()
        assert walker.refused.isEmpty() && walker.walk().shape.getBounds() == glass.getBounds() && walker.proposedBtn.enabled : 'Undo shows the glass again, with its proposal'
        // P: the two become one cell, one step of Undo
        int stepsBefore = walker.cellEdits.history.size()
        press(KeyEvent.VK_P)
        assert manager.getCount() == 5 && cellOn(CELLS[7]) != null && cellOn(glassAt)?.getBounds() == cellOn(CELLS[7]).getBounds() : 'P joined the glass and the outline on cell 7'
        assert walker.cellEdits.history.size() == stepsBefore + 1 && walker.cellEdits.history.last().label == 'join with the proposed neighbour'
        assert clean(walker.walkLine.text).contains('Joined: 2 outlines are one cell now, checked by you.') && walker.stateOf(cellOn(CELLS[7]), walker.carriedIn(walker.cellRois())).checked == true
        assert walker.walk().proposal == null && !walker.proposedBtn.enabled && dashedPink().isEmpty() : 'The joined cell holds a spot: nothing more is proposed'
        walker.undoBtn.doClick()
        assert manager.getCount() == 4 && cellOn(glassAt) == null && cellOn(CELLS[7]) == null && walker.walk().shape.getBounds() == glass.getBounds() : 'One Undo takes the join back'
        // the button does what P does
        walker.proposedBtn.doClick()
        assert manager.getCount() == 5 && cellOn(CELLS[7]) != null && cellOn(glassAt)?.getBounds() == cellOn(CELLS[7]).getBounds()
        walker.undoBtn.doClick()
        assert manager.getCount() == 4 && walker.walk().shape.getBounds() == glass.getBounds()
        // K keeps the glass as a cell of its own: still apart from the outline on cell 7
        press(KeyEvent.VK_K)
        assert manager.getCount() == 5 && cellOn(glassAt) != null && cellOn(CELLS[7]) == null
        walker.undoBtn.doClick()
        assert manager.getCount() == 4
        // J keeps its meaning: the next click names the neighbour, and nothing is joined before it
        press(KeyEvent.VK_J)
        assert walker.walk().join == true && manager.getCount() == 4
        press(KeyEvent.VK_P)
        assert walker.walk().join == true && manager.getCount() == 4 : 'P waits while J waits for its click'
        press(KeyEvent.VK_ESCAPE)
        assert walker.walk().join == false && manager.getCount() == 4 && walker.proposedBtn.enabled
        press(KeyEvent.VK_ESCAPE)
        assert walker.walk() == null && walker.spotJoins().size() == 1 && walker.proposals.size() == 8 : 'Nothing was joined without P'
    }
    // a join taken with P is recorded so: Checked_how "joined as the ionomycin spots proposed" (Chosen_how and Shape_changed
    // "joined", as for J), and the record says how many measured cells hold such a join
    onUI {
        walker.checkBtn.doClick()
        while (walker.walk().shape.getBounds() != glass.getBounds()) press(KeyEvent.VK_S)
        press(KeyEvent.VK_P)
        assert manager.getCount() == 5 && walker.stateOf(cellOn(CELLS[7]), walker.carriedIn(walker.cellRois())).checkedHow == 'joined as the ionomycin spots proposed'
        press(KeyEvent.VK_ESCAPE)
        assert walker.walk() == null
    }
    measure(walker)
    List walkerRegistry = fourth.loader.loadClass('CalciumCsv').read(file(walker, '_roi_registry.csv')); List head = walkerRegistry[0]
    List joinedRows = walkerRegistry.drop(1).findAll { it[head.indexOf('Checked_how')] == 'joined as the ionomycin spots proposed' }
    assert joinedRows.size() == 1 && joinedRows[0][head.indexOf('Chosen_how')] == 'joined' && joinedRows[0][head.indexOf('Shape_changed')] == 'joined' && joinedRows[0][head.indexOf('Checked_by_person')] == 'true' && joinedRows[0].last() == '1' : walkerRegistry
    List spotLines = file(walker, '_what_was_done.txt').text.readLines().findAll { it.startsWith('Ionomycin spots in the measured cells') }
    assert spotLines.size() == 1 && spotLines[0].contains('. No cell was added or removed because of them; 1 cell holds a join they proposed, made by a person pressing P in Check one by one (Checked_how "joined as the ionomycin spots proposed"). The spots: ') : spotLines
    println 'PASS: Check one by one names the join the spots propose and draws the neighbour dashed pink; P or its button joins the two as one step of Undo, N, K and J leave them apart; without spots there is no P; it waits while the spots are found; a join taken with P is recorded as such'
    onUI { walker.changeRecording(0) }
    assert appeared.isEmpty() : 'A window appeared: ' + appeared
} catch (Throwable t) {
    t.printStackTrace()
    System.exit(1)
}
System.exit(0)
