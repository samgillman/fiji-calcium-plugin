// Suggestions flagged as thin strips, and Step 2's gray picture, driven through the whole plugin on a small synthetic
// recording; no window is shown (with -Dapple.awt.UIElement=true no Dock icon appears on a Mac, and a window that opens all the
// same fails the test). The window is laid out and painted into a picture.
//   strips  a suggestion inside which no circle of 7 pixels fits: drawn violet, dash and dot, with its own Show switch while
//           there are some; never taken by Accept likely or Accept unsure too; one click takes it; Check one by one shows
//           it; the hover and the walk say why; a very bright outline is drawn red (test_progress checks that the suggest
//           step never flags one as a thin strip)
//   gray    the gray picture: the frames before the response in gray on a square-root scale from 0 to 24 gray levels times
//           the brightness scale, only that channel on, still blind, back to the colours from Before response; from the
//           all-frames picture it asks for the frames first; the response view, the saved pictures and Step 4 never show
//           it; the tables of the same cells are the same with the gray picture on
//   wide    (only with -Dcalcium.test.before=<an earlier plugin file>) the window is no wider than with that plugin
import ij.*
import ij.gui.*
import ij.plugin.frame.RoiManager
import ij.process.*
import javax.swing.*
import java.awt.Color
import java.awt.event.KeyEvent
import java.util.concurrent.TimeUnit

String pluginPath = System.getProperty('calcium.test.plugin') ?: 'scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'
String earlierPlugin = System.getProperty('calcium.test.before')
def onUI = { Closure c -> try { SwingUtilities.invokeAndWait(c as Runnable) } catch (java.lang.reflect.InvocationTargetException e) { throw e.cause } }   // a failed check says what failed
def clean = { s -> s == null ? '' : s.toString().replaceAll('<[^>]+>', ' ').replaceAll('&nbsp;', ' ').replaceAll('\\s+', ' ').trim() }
def work = new File('build/test-output/suggestion-views').absoluteFile; work.deleteDir(); work.mkdirs()
def appeared = Collections.synchronizedList([])
java.awt.Toolkit.defaultToolkit.addAWTEventListener({ event ->
    if (event.ID == java.awt.event.WindowEvent.WINDOW_OPENED) { appeared << ('' + event.window); event.window.dispose() }
} as java.awt.event.AWTEventListener, java.awt.AWTEvent.WINDOW_EVENT_MASK)

// 30 frames of 300 x 300: round cells (radius 9) that brighten from frame 15 on, one of them much brighter than the rest, and
// the left two thirds of the field brightening from frame 15 on
List CELLS = [[60, 60], [150, 60], [240, 60], [60, 150], [150, 150]]
def recording = { String title ->
    int w = 300, h = 300; def random = new Random(5); def stack = new ImageStack(w, h)
    (1..30).each { int f -> def ip = new ShortProcessor(w, h)
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            double v = 100 + random.nextGaussian(); CELLS.eachWithIndex { c, i -> if (Math.hypot(x - c[0], y - c[1]) < 9) v += (i == 4 ? 90 : 30) + (f >= 15 ? 25 : 0) }
            if (f >= 15 && x < 200) v += 25                                // the left of the field rises: a response the plugin finds
            ip.set(x, y, (int) Math.round(v)) }
        stack.addSlice('' + f, ip) }
    new ImagePlus(title, stack)
}
def outline = { List c -> new OvalRoi(c[0] - 9, c[1] - 9, 18, 18) }
// a suggestion as the suggest step makes it (radius: the widest circle inside; strip: grade up to 2 and radius under 7, the rule
// test_progress checks on the suggest step itself)
def suggestion = { Roi r, int grade, double radius -> def b = r.getBounds()
    [roi: r, grade: grade, ev: [grade, r.getContainedPoints().length, 0, 0, 5, 0, 0, 0] as double[], cx: (int) b.getCenterX(), cy: (int) b.getCenterY(), edge: false, blind: true,
     radius: radius, strip: grade <= 2 && radius < 7d, stripLimit: 7d] }

RoiManager manager
ij.macro.Interpreter.batchMode = true
Prefs.set('calcium.steps.check_updates', false)
if (new File('/usr/bin/false').canExecute()) Prefs.set('calcium.steps.cellpose_python', '/usr/bin/false')   // Cellpose is never run here
onUI { manager = new RoiManager(false) }
RoiManager.metaClass.constructor = { boolean hidden -> manager }
int framesAsked = 0
def start = { ImagePlus imp, Map options = [:] ->
    Script script = new GroovyShell(getClass().classLoader, new Binding()).parse(new File(options.plugin ?: pluginPath))
    def loader = script.getClass().classLoader, binding = new Binding([CALCIUM_TEST_GUI: true]); script.setBinding(binding)
    def Start = loader.loadClass('CalciumStartDialog')
    Start.metaClass.static.ask = { List labels, String pre, String folder, String fromDisk = null ->
        [recording: labels.find { it.contains(':  ' + imp.title + '   (') }, look: false, blind: true, folder: work.path, file: null] }
    Start.metaClass.static.askBlindFrames = { def steps -> framesAsked++; [1, 10] as int[] }
    def Outlines = loader.loadClass('CalciumOutlines')
    Outlines.metaClass.static.ask = { java.awt.Component parent, String title, String text, List choices -> -1 }
    script.run()
    [hooks: binding.getVariable('hooks'), loader: loader]
}
def narrowest = { hooks -> int w = 0; onUI { def find; find = { java.awt.Container c -> c.getComponents().each { if (it instanceof JScrollPane && w == 0) { it.validate(); w = it.getViewport().getView().getMinimumSize().width as int }; if (it instanceof java.awt.Container) find(it) } }; find(hooks.frame.getContentPane()) }; w }
def paint = { hooks -> java.awt.image.BufferedImage image = null
    onUI { def pane = hooks.frame.contentPane as JComponent; hooks.frame.setSize(hooks.frame.getPreferredSize())
        def forget, lay
        forget = { java.awt.Component c -> c.invalidate(); if (c instanceof java.awt.Container) (c as java.awt.Container).components.each { forget(it) } }
        lay = { java.awt.Component c -> if (c instanceof java.awt.Container) { (c as java.awt.Container).doLayout(); (c as java.awt.Container).components.each { lay(it) } } }
        forget(hooks.frame); lay(hooks.frame); forget(hooks.frame); lay(hooks.frame)
        image = new java.awt.image.BufferedImage(Math.max(1, pane.width), Math.max(1, pane.height), java.awt.image.BufferedImage.TYPE_INT_RGB); def g = image.createGraphics(); try { pane.paint(g) } finally { g.dispose() } }
    image }
def measure = { hooks ->
    onUI { hooks.sensBox.setSelected(false); hooks.go.doClick() }
    long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(120); boolean busy = true
    while (busy && System.nanoTime() < end) { Thread.sleep(50); onUI { busy = !hooks.go.isEnabled() } }
    assert !busy : 'Measure and save did not finish'
    File dir = hooks.outDir
    // the tables as text, and the pictures saved with them (the colour picture, with the cells outlined, and the check pictures)
    // as digests of their bytes
    ['_gray_values_raw.csv', '_background_next_to_each_cell.csv', '_gray_values_background_corrected_native.csv'].collect { new File(dir, dir.name + it).getText('UTF-8') } +
        ['_picture_colour.tif', '_picture_colour_cells_outlined.png', '_cells_and_background_areas.png', '_picture_all_frames.tif'].collect { String ending ->
            File f = new File(dir, dir.name + ending); assert f.isFile() : 'Measure and save wrote no ' + f.name
            ending + ' ' + java.security.MessageDigest.getInstance('SHA-256').digest(f.bytes).encodeHex().toString() }
}
def waitFor = { String what, Closure ready -> long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(30); boolean ok = false
    while (!ok && System.nanoTime() < end) { onUI { ok = ready() }; if (!ok) Thread.sleep(25) }; assert ok : 'Timed out waiting for ' + what }
def active = { ImagePlus p -> (p as CompositeImage).getActiveChannels()[0..<p.getNChannels()].collect { it ? '1' : '0' }.join('') }
def lutAt = { ImagePlus p, int channel, int i -> def lut = (p as CompositeImage).getChannelLut(channel); [lut.getRed(i), lut.getGreen(i), lut.getBlue(i)] }

try {
    def imp = recording('views.tif'); imp.show()
    def a = start(imp); def hooks = a.hooks; def Steps = a.loader.loadClass('CalciumSteps')
    def steps = hooks.steps; def picture = steps.colourPic
    Color violet = new Color(190, 130, 255)
    // ---- thin strips ----
    // likely: A, B; unsure: C; a strip graded likely (40 x 6), a strip graded unsure (5 x 50), a thin outline that is very bright
    def stripLikely = new Roi(20, 250, 40, 6), stripUnsure = new Roi(250, 200, 5, 50), thinBright = new Roi(120, 250, 40, 6)
    List sug = [suggestion(outline(CELLS[0]), 1, 9.4d), suggestion(outline(CELLS[1]), 1, 9.4d), suggestion(outline(CELLS[2]), 2, 9.4d),
                suggestion(stripLikely, 1, 3d), suggestion(stripUnsure, 2, 2.5d), suggestion(thinBright, 3, 3d)]
    onUI {
        assert !hooks.legend.components.contains(hooks.stripLegend) : 'No Show switch for thin strips while there are none'
        hooks.proposals.addAll(sug); hooks.refresh(true)
        assert hooks.kindOf(sug[3]) == 'strip' && hooks.kindOf(sug[4]) == 'strip' && hooks.kindOf(sug[5]) == 'g3' && hooks.kindOf(sug[0]) == 'g1'
        assert hooks.acceptAllBtn.text == 'Accept likely (2)' : hooks.acceptAllBtn.text
        assert clean(hooks.status.text).contains('Suggestions left: 2 likely, 1 unsure, 1 very bright (precipitate?), 2 thin strips') : clean(hooks.status.text)
        assert hooks.legend.components.contains(hooks.stripLegend) && hooks.showSwitches.strip.text == 'thin strip?'
        def drawn = picture.getOverlay().toArray()
        def violetOnes = drawn.findAll { it.strokeColor == violet }
        assert violetOnes.size() == 2 && violetOnes.every { it.getStroke().getDashArray() != null } && violetOnes*.bounds as Set == [stripLikely.bounds, stripUnsure.bounds] as Set
        assert drawn.count { it.strokeColor == new Color(255, 70, 70) } == 1 : 'the very bright thin outline is drawn red, as before'
        String why = clean(hooks.evidenceText(sug[3]))
        assert why.startsWith('Suggestion: thin strip (the reviewers of the 13 recordings of 18 Nov 2026 took none of the 72 such outlines they were shown)') && why.contains('The widest circle that fits inside has a radius of 3.0 pixels, under 7: Accept likely and Accept unsure too leave it out. Graded likely a cell') : why
        assert clean(hooks.hoverAt(40, 253)).contains('thin strip') : 'the hover says why'
        assert hooks.openItems().count { it.kind == 'suggestion' && it.p?.strip } == 2 : 'Check one by one goes through the thin strips too'
        // a click hides and shows them; the line under the switches names them
        hooks.legendClicked('strip', false)
        assert picture.getOverlay().toArray().count { it.strokeColor == violet } == 0 && clean(hooks.hiddenLine.text).contains('thin strip?')
        assert !hooks.acceptAt(40, 253) : 'a hidden strip is not taken by a click'
        hooks.legendClicked('strip', false)
        // Accept likely takes the two likely outlines, never the strip graded likely
        assert hooks.acceptAll() == 2 && manager.getCount() == 2
        assert hooks.acceptAllBtn.text == 'Accept unsure too (1)' : 'the strip graded unsure is not counted: ' + hooks.acceptAllBtn.text
        assert hooks.acceptUnsure() == 1 && manager.getCount() == 3
        assert !hooks.acceptAllBtn.enabled && clean(hooks.status.text).contains('0 likely, 0 unsure, 1 very bright (precipitate?), 2 thin strips')
        // one click takes a strip, and the record says it was clicked, with its grade
        assert hooks.acceptAt(40, 253) && manager.getCount() == 4
        def taken = hooks.stateOf(hooks.cellRois().find { it.bounds == stripLikely.bounds }, [:])
        assert taken.how == 'clicked suggestion' && taken.grade == 'likely' && taken.checked == true
        assert clean(hooks.status.text).contains('1 thin strip') && !clean(hooks.status.text).contains('1 thin strips')
        // the walk shows the last strip with its reason
        hooks.checkBtn.doClick()
        while (hooks.walk() != null && !(hooks.walk().item?.p?.strip)) hooks.walkKey(KeyEvent.VK_S, true)
        assert hooks.walk() != null && clean(hooks.walkLine.text).contains('Suggestion: thin strip') : clean(hooks.walkLine.text)
        hooks.walkKey(KeyEvent.VK_N, true)                                  // not a cell: refused, as any suggestion
        hooks.walkKey(KeyEvent.VK_ESCAPE, true)
        hooks.refresh(true)
        assert !hooks.legend.components.contains(hooks.stripLegend) : 'With no strip left the switch leaves the row'
    }
    assert appeared.isEmpty() : 'No window may be shown: ' + appeared
    println 'PASS: thin strips are drawn violet with their own switch, left out of Accept likely and Accept unsure too, taken by one click, shown by Check one by one with their reason; a very bright outline is drawn red'

    // ---- the gray picture ----
    List<String> tablesColour = measure(hooks)
    float[] blindPic = steps.blindPic
    onUI {
        assert steps.blind && !steps.grayLook && active(picture) == '110'
        assert [hooks.viewAllBtn, hooks.viewBaselineBtn, hooks.viewGrayBtn, hooks.viewResponseBtn]*.text == ['All frames', 'Before response', 'Gray', 'Response'] && hooks.viewSwitch.parts.size() == 4
        hooks.viewGrayBtn.doClick()
        assert framesAsked == 1 : 'Already blind: the gray picture of the same frames, nothing asked'
        assert steps.grayLook && steps.blind && hooks.viewGrayBtn.getUI().chosen && !hooks.viewBaselineBtn.getUI().chosen
        assert active(picture) == '010' : 'only the channel with the picture: no red, no response'
        assert lutAt(picture, 2, 0) == [0, 0, 0] && lutAt(picture, 2, 64) == [128, 128, 128] && lutAt(picture, 2, 255) == [255, 255, 255] : 'gray on a square-root scale'
        double top = steps.scaled(Steps.GRAY_TOP)
        assert Steps.GRAY_TOP == 24d && top == 3 * steps.scaled(Steps.SHOW_MAX) && steps.grayTop == top : 'white at 3 times the top of the colours, times the brightness scale'
        def ci = picture as CompositeImage; ci.setC(2); assert Math.abs(ci.getDisplayRangeMax() - top) < 1e-9 && ci.getDisplayRangeMin() == 0d; ci.setC(1)
        assert (picture.getStack().getPixels(2) as float[]) == blindPic && (picture.getStack().getPixels(3) as float[]).every { it == 0f } : 'the same picture, nothing of the response'
        String grayLine = 'Gray, square root: frames 1–10, 0 to ' + Steps.levels(top) + ' gray levels (the colours show 0 to ' + Steps.levels(steps.scaled(Steps.SHOW_MAX)) + '). Still blind; a view only.'
        assert clean(hooks.selectionNote.text) == grayLine : clean(hooks.selectionNote.text)
        assert hooks.selectionBasis() == 'Before the response, blind (frames 1-10)' : 'a view only: still blind'
        assert steps.colourComposite(false).getChannelLut(2).getGreen(255) == 255 && steps.colourComposite(false).getChannelLut(2).getRed(255) == 0 : 'the saved colour picture is green as always'
    }
    def grayPainted = paint(hooks)
    assert grayPainted.width > 300 && appeared.isEmpty()
    List<String> tablesGray = measure(hooks)
    assert tablesGray == tablesColour : 'The same cells give the same tables and the same saved pictures with the gray picture on'
    // Step 4 (the page and the Fiji window) takes a picture of the colour picture when it opens: with the gray picture on it
    // gets the colours, and Step 2 goes on showing gray. Lit pixels: not black; gray: red, green and blue alike.
    def lookOf = { java.awt.image.BufferedImage im -> int gray = 0, green = 0, lit = 0
        for (int y = 0; y < im.height; y++) for (int x = 0; x < im.width; x++) { int rgb = im.getRGB(x, y), r = (rgb >> 16) & 255, g = (rgb >> 8) & 255, b = rgb & 255
            if (r + g + b == 0) continue; lit++; if (r == g && g == b) gray++; if (g > r && g > b) green++ }
        [lit: lit, gray: gray, green: green] }
    Map handed = null
    onUI {
        handed = hooks.forStepFour()
        assert steps.grayLook && hooks.analysisMeasurement().picture.is(picture) && !handed.picture.is(picture) : 'Step 4 gets a copy; the window keeps its picture'
        Map looks = lookOf((handed.picture as ImagePlus).getBufferedImage()), stays = lookOf(picture.getBufferedImage())
        assert looks.lit > 0 && looks.gray == 0 && looks.green >= looks.lit * 0.9 : 'Step 4 is handed the picture in its colours: ' + looks
        assert stays.lit > 0 && stays.gray == stays.lit && active(picture) == '010' : 'Step 2 still shows the gray picture: ' + stays
        def fijiStep4 = a.loader.loadClass('CalciumAnalysisWindow').newInstance(handed)   // built, never shown
        assert lookOf(fijiStep4.snapshot).gray == 0 && lookOf(fijiStep4.snapshot).lit == looks.lit : 'the Fiji Step 4 window has the picture in its colours'
        fijiStep4.dispose()
    }
    def page = a.loader.loadClass('CalciumAnalysisSession').newInstance(handed)
    Map onPage = lookOf(javax.imageio.ImageIO.read(new ByteArrayInputStream(page.picture as byte[])))
    assert onPage.lit > 0 && onPage.gray == 0 : 'the Step 4 page has the picture in its colours: ' + onPage
    onUI { hooks.viewBaselineBtn.doClick(); assert hooks.forStepFour().picture.is(picture) && !steps.grayLook : 'in the colours Step 4 gets the window\'s own picture, as before'; hooks.viewGrayBtn.doClick(); assert steps.grayLook }
    onUI {
        assert steps.grayLook : 'measuring leaves the view as it was'
        hooks.viewBaselineBtn.doClick()
        assert framesAsked == 1 && !steps.grayLook && active(picture) == '110' && hooks.viewBaselineBtn.getUI().chosen : 'Before response goes back to the colours of the same frames'
        assert lutAt(picture, 2, 255) == [0, 255, 0] && Math.abs((picture as CompositeImage).with { setC(2); double m = getDisplayRangeMax(); setC(1); m } - steps.scaled(Steps.SHOW_MAX)) < 1e-9
        hooks.viewAllBtn.doClick()
        assert !steps.blind && !steps.grayLook && active(picture) == '110'
        hooks.viewGrayBtn.doClick()                                         // from the all-frames picture: the frames are asked first
    }
    waitFor('the gray picture of the frames before the response') { steps.blind && steps.grayLook }
    onUI {
        assert framesAsked == 2 && hooks.viewGrayBtn.getUI().chosen && active(picture) == '010' && hooks.selectionBasis() == 'Before the response, blind (frames 1-10)'
        hooks.viewResponseBtn.doClick()
    }
    waitFor('the response picture') { !steps.blind && hooks.viewResponseBtn.enabled }
    onUI {
        assert steps.found && !steps.grayLook && lutAt(picture, 2, 255) == [0, 255, 0] && active(picture) == '111' : 'the response view is in colour'
    }
    assert appeared.isEmpty() : 'No window may be shown: ' + appeared
    println 'PASS: the gray picture shows the frames before the response on a square-root scale to 24 gray levels times the scale, stays blind, changes no table and no saved picture, Step 4 gets the colours, and it gives way to the colours'

    if (earlierPlugin) {
        onUI { hooks.changeRecording(0) }
        int now = narrowest(hooks)
        def b = start(recording('views_before.tif').with { it.show(); it }, [plugin: earlierPlugin])
        int before = narrowest(b.hooks)
        assert now <= before : 'The window is no wider than with the earlier plugin: ' + now + ' against ' + before
        println 'PASS: the window is no wider than with the earlier plugin (' + now + ' against ' + before + ' pixels)'
    }
} finally {
    ij.macro.Interpreter.batchMode = false
}
assert appeared.isEmpty() : 'No window may be shown: ' + appeared
println 'All suggestion view checks passed.'
System.exit(0)
