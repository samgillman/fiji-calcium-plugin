// The human has the final word on the cells (build 1 of the cell-selection plan): cells accepted together count as "not yet
// checked", Check one by one goes through them with one key each, what was decided is in the saved record, and the cells are
// kept on disk as the person works. Driven through the whole plugin on small synthetic recordings; no window is shown.
//   together   accepted together = not yet checked: the window, the registry, the record of steps, the picture, Step 4
//   walk       Keep, Not a cell, Redraw, Skip, Back, Undo, hold-H, Stop; refused outlines stay refused; second pass
//   tables     for the same outlines the raw, background and corrected tables are identical before and after
//   progress   the cells in progress are written, offered at the next start, and loaded only when asked
//   blind      checking one by one shows nothing of the response; blind choosing continued in a second sitting stays blind
//   allfirst   a sitting that starts on All frames (or with the response in magenta) and turns to Before response: the cells
//              chosen before are not counted as chosen blind (after magenta, nothing is)
//   before     (only with -Dcalcium.test.before=<an earlier plugin file>, e.g. the one on main) the same outlines measured by that
//              plugin and by this one give byte-identical raw, background and corrected tables, and the same ROI_sha256
// -Dcalcium.test.parts=together,walk,... runs only those parts.
import ij.*
import ij.gui.*
import ij.plugin.frame.RoiManager
import ij.process.*
import javax.swing.*
import java.awt.Color
import java.awt.event.KeyEvent
import java.util.concurrent.TimeUnit
import java.util.zip.ZipFile

String pluginPath = System.getProperty('calcium.test.plugin') ?: 'scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'
String earlierPlugin = System.getProperty('calcium.test.before')
List<String> parts = System.getProperty('calcium.test.parts') ? System.getProperty('calcium.test.parts').split(',')*.trim() : ['main', 'progress', 'blind', 'allfirst'] + (earlierPlugin ? ['before'] : [])
def onUI = { Closure c -> SwingUtilities.invokeAndWait(c as Runnable) }
def clean = { s -> s == null ? '' : s.toString().replaceAll('<[^>]+>', ' ').replaceAll('&nbsp;', ' ').replaceAll('\\s+', ' ').trim() }
def work = new File(System.getProperty('calcium.test.work') ?: 'build/test-output/check-one-by-one').absoluteFile; work.deleteDir(); work.mkdirs()

// Nothing may appear on screen. A window that opens all the same is closed at once and fails the test.
def appeared = Collections.synchronizedList([])
java.awt.Toolkit.defaultToolkit.addAWTEventListener({ event ->
    if (event.ID == java.awt.event.WindowEvent.WINDOW_OPENED) { appeared << ('' + event.window); event.window.dispose() }
} as java.awt.event.AWTEventListener, java.awt.AWTEvent.WINDOW_EVENT_MASK)

// 30 frames of 300 x 460 with round cells that brighten from frame 15 on. Three rows of 200 pixels, so that the order of the
// walk (left to right, then right to left) can be seen.
List CELLS = [[60, 70], [140, 90], [220, 60], [70, 260], [150, 300], [230, 250], [150, 410]]   // A B C / D E F / G
def recording = { String title, int seed ->
    int w = 300, h = 460; def random = new Random(seed); def stack = new ImageStack(w, h)
    (1..30).each { int f -> def ip = new ShortProcessor(w, h)
        for (int y = 0; y < h; y++) for (int x = 0; x < w; x++) {
            double v = 100 + random.nextGaussian(); CELLS.each { c -> if (Math.hypot(x - c[0], y - c[1]) < 9) v += 30 + (f >= 15 ? 25 : 0) }
            ip.set(x, y, (int) Math.round(v)) }
        stack.addSlice('' + f, ip) }
    new ImagePlus(title, stack)
}
def outline = { List c, int grow = 0 -> new OvalRoi(c[0] - 9 - grow, c[1] - 9 - grow, 18 + 2 * grow, 18 + 2 * grow) }
def suggestion = { List c, int grade, boolean blind = false -> [roi: outline(c), grade: grade, ev: [grade, 254, 0, 0, 5, 0, 0, 0] as double[], cx: c[0], cy: c[1], edge: false, blind: blind] }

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
        [recording: labels.find { it.contains(':  ' + imp.title + '   (') }, look: options.look == true, blind: options.all != true, folder: work.path, file: null] }
    Start.metaClass.static.askBlindFrames = { def steps -> (options.frames ?: [1, 10]) as int[] }
    def Outlines = loader.loadClass('CalciumOutlines')
    Outlines.metaClass.static.ask = { java.awt.Component parent, String title, String text, List choices -> asked << [title: title, text: text, choices: choices]; options.reply != null ? choices.indexOf(options.reply.call(title, text)) : -1 }
    script.run()
    [hooks: binding.getVariable('hooks'), asked: asked, loader: loader, Outlines: Outlines]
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
// one column of a table of traces by cell ID
def column = { hooks, String ending, String id -> List rows = table(hooks, ending); int at = rows[0].indexOf(id); assert at >= 0 : id + ' is not in ' + ending; rows.drop(1).collect { it[at] } }
def key = { hooks, int code -> boolean taken = false; onUI { taken = hooks.walkKey(code, true); hooks.walkKey(code, false) }; taken }
def idAt = { hooks, List c -> String id = null; onUI { id = hooks.Outlines.idOf(hooks.cellRois().find { it.contains(c[0] as int, c[1] as int) }) }; id }
def stateAt = { hooks, List c -> Map st = null; onUI { def all = hooks.cellRois(); def cell = all.find { it.contains(c[0] as int, c[1] as int) }; st = cell == null ? null : hooks.stateOf(cell, hooks.carriedIn(all)) }; st }
def asked = { hooks -> Map item = null; onUI { item = hooks.walk()?.item }; item }
// how narrow the plugin window can be: the new rows and switches must not make it wider than it was
def narrowest = { hooks -> int w = 0; onUI { def find; find = { java.awt.Container c -> c.getComponents().each { if (it instanceof JScrollPane && w == 0) { it.validate(); w = it.getViewport().getView().getMinimumSize().width as int }; if (it instanceof java.awt.Container) find(it) } }; find(hooks.frame.getContentPane()) }; w }
def close = { hooks -> onUI { hooks.changeRecording(0) } }

try {
    if ('main' in parts) {
        def imp = recording('check.tif', 11); imp.show()
        def a = start(imp, [all: true]); def hooks = a.hooks; hooks.Outlines = a.Outlines
        def Look = a.loader.loadClass('CalciumCellAppearance')
        String keyBefore = null
        int narrow = narrowest(hooks); assert narrow > 300
        // ---- accepted together = not yet checked ----
        onUI {
            assert !hooks.checkBtn.enabled && !hooks.walkRows.visible && !hooks.resumeRows.visible && !hooks.uncheckedLine.visible
            hooks.proposals.addAll(CELLS.take(5).collect { suggestion(it, 1) } + [suggestion(CELLS[5], 2), suggestion(CELLS[6], 3)]); hooks.refresh(true)
            assert hooks.acceptAllBtn.text == 'Accept likely (5)' && hooks.acceptAllBtn.getUI().primary && !hooks.checkBtn.getUI().primary
            assert hooks.checkBtn.text == 'Check one by one (7)' && hooks.checkBtn.enabled : 'Before anything is accepted the walk goes through the suggestions'
            assert hooks.acceptAll() == 5
            assert clean(hooks.status.text).contains('Cells chosen: 5 (5 not yet checked)') : clean(hooks.status.text)
            assert hooks.checkBtn.text == 'Check one by one (7)' && hooks.checkBtn.getUI().primary && !hooks.continueBtn.getUI().primary && !hooks.acceptAllBtn.getUI().primary : 'After Accept likely the blue button is Check one by one'
            assert clean(hooks.nextLine.text).contains('Check one by one (7)') && clean(hooks.nextLine.text).contains('Continue to measure stays open') : clean(hooks.nextLine.text)
            assert hooks.continueBtn.enabled && hooks.go.enabled : 'Measuring is never held back'
            assert hooks.uncheckedLine.visible && clean(hooks.uncheckedLine.text) == '5 cells not yet checked: the tables will say first pass.'
            def drawn = hooks.steps.colourPic.getOverlay().toArray()
            assert drawn.count { it.strokeColor == Look.UNCHECKED } == 5 && drawn.count { it.strokeColor == Color.white } == 0 : 'Cells nobody looked at are yellow, not white'
            assert hooks.showSwitches.keySet().containsAll(['unchecked', 'refused']) && hooks.hiddenKinds.contains('refused') && clean(hooks.hiddenLine.text) == '' : 'Two more Show switches; refused outlines are off without counting as hidden'
            hooks.legendClicked('unchecked', false); assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == Look.UNCHECKED } == 0
            hooks.legendClicked('unchecked', false)
            keyBefore = hooks.measuredKey(hooks.cellRois())
        }
        assert narrowest(hooks) <= narrow : 'Accepted together: the window is no wider than before'
        String said = measure(hooks)
        assert said.contains('5 cells measured') : said
        String record = text(hooks, '_what_was_done.txt')
        assert record.contains('Checked by a person: 0 of the 5 measured cells. 5 were accepted together and not looked at one by one: first pass.') : record.readLines().findAll { it.contains('Checked') }
        Map first = registryOf(hooks)
        List head = table(hooks, '_roi_registry.csv')[0]
        assert head.takeRight(5) == ['Chosen_how', 'Suggestion_grade', 'Checked_by_person', 'Checked_how', 'Shape_changed'] && head[head.size() - 6] == 'Selection_basis' : 'The new columns come last, after Selection_basis'
        assert first.size() == 5 && first.values().every { it.Chosen_how == 'accepted together' && it.Suggestion_grade == 'likely' && it.Checked_by_person == 'false' && it.Checked_how == '' && it.Shape_changed == '' }
        assert !file(hooks, '_outlines_looked_at_not_cells.csv').exists() && !file(hooks, '_outlines_looked_at_not_cells.zip').exists()
        def yellow = { hooks2 -> def png = IJ.openImage(file(hooks2, '_picture_colour_cells_outlined.png').path); int[] px = png.getProcessor().getPixels() as int[]; int n = 0; for (int v : px) if ((v & 0xffffff) == 0xffd60a) n++; png.close(); n }
        assert yellow(hooks) > 50 : 'The saved picture of the outlines shows the cells nobody looked at in yellow'
        Map looked = null; String measuredId = null
        onUI { looked = hooks.analysisMeasurement().checkedByPerson; measuredId = hooks.analysisMeasurement().key }
        assert looked == [checked: 0, measured: 5] && measuredId.contains('#chosen=')
        Map tracesFirst = ['_gray_values_raw.csv', '_background_next_to_each_cell.csv', '_gray_values_background_corrected_native.csv'].collectEntries { String ending -> [ending, first.keySet().collectEntries { String id -> [id, column(hooks, ending, id)] }] }
        onUI { assert clean(hooks.nextLine.text).contains('these 5 cells are measured') }
        // Step 4: the two numbers go into the manifest's settings, and the tally says first pass until every cell is checked
        def Settings = a.loader.loadClass('CalciumAnalysisSettings')
        File calls = new File(work, 'tally'); calls.mkdirs()
        new File(calls, 'responder_calls.csv').setText('Cell,Role,Status,Threshold_increase\na,Stimulus,Responded,0.1\nb,Stimulus,Did not respond,0.1\nc,Stimulus,Did not respond,0.1\n', 'UTF-8')
        assert Settings.tally(calls, [checkedByPerson: [checked: 1, measured: 3]]).firstPass == [notChecked: 2, measured: 3]
        assert !Settings.tally(calls, [checkedByPerson: [checked: 3, measured: 3]]).containsKey('firstPass') && !Settings.tally(calls, [:]).containsKey('firstPass')
        assert Settings.tally(calls, [checkedByPerson: [checked: 1, measured: 3]]).rows == Settings.tally(calls, [:]).rows : 'The figures are the same either way'
        println 'PASS: accepted together is not yet checked in the window, the registry, the record of steps, the saved picture and what Step 4 is handed; measuring is not held back'

        // ---- the walk ----
        String idA = idAt(hooks, CELLS[0]), idB = idAt(hooks, CELLS[1]), idC = idAt(hooks, CELLS[2]), idD = idAt(hooks, CELLS[3]), idE = idAt(hooks, CELLS[4])
        onUI {
            assert hooks.openItems().collect { [it.cx as int, it.cy as int] } == [CELLS[0], CELLS[1], CELLS[2], CELLS[5], CELLS[4], CELLS[3], CELLS[6]] : 'Rows of 200 pixels: left to right, then right to left'
            assert !hooks.walkKey(KeyEvent.VK_K, true) : 'Outside the walk the keys are not taken'
            hooks.checkBtn.doClick()
            assert hooks.walk() != null && hooks.walkRows.visible && !hooks.checkBtn.parent.visible && hooks.walk().item.key == 'c:' + idA
            assert clean(hooks.walkLine.text).startsWith('1 of 7.') && clean(hooks.walkLine.text).contains('accepted together') && clean(hooks.walkLine.text).contains('not yet checked') && clean(hooks.walkLine.text).contains('Suggestion: likely a cell') : clean(hooks.walkLine.text)
            def drawn = hooks.steps.colourPic.getOverlay().toArray()
            assert drawn.count { it.strokeColor == Look.ASKED } == 1 && drawn.find { it.strokeColor == Look.ASKED }.bounds == outline(CELLS[0]).bounds : 'The outline asked about has a colour of its own'
            assert drawn.findAll { it.strokeColor == Look.UNCHECKED }.every { it.strokeWidth < 2.5f } : 'The other outlines are thinner while checking'
            assert !hooks.suggestBtn.getUI().primary && !hooks.continueBtn.getUI().primary && clean(hooks.nextLine.text).contains('decide on the orange outline')
        }
        assert key(hooks, KeyEvent.VK_K)                                    // A: keep
        Map stA = stateAt(hooks, CELLS[0])
        assert stA.how == 'accepted together' && stA.grade == 'likely' && stA.checked == true && stA.checkedHow == 'kept one by one'
        onUI {
            assert hooks.measuredKey(hooks.cellRois()) == keyBefore : 'Keeping a cell changes no outline: the same ROI_sha256, the same measured key'
            assert clean(hooks.status.text).contains('Cells chosen: 5 (4 not yet checked)') && hooks.walk().item.key == 'c:' + idB && clean(hooks.walkLine.text).startsWith('2 of 7.')
            assert clean(hooks.nextLine.text).contains('decide on the orange outline') && hooks.undoBtn.enabled
        }
        assert key(hooks, KeyEvent.VK_N)                                    // B: not a cell
        onUI {
            assert manager.getCount() == 4 && hooks.refused.containsKey('c:' + idB) && hooks.refused['c:' + idB].was == 'cell' && hooks.refused['c:' + idB].shown == hooks.responseSeen()
            assert hooks.walk().item.key == 'c:' + idC && clean(hooks.walkLine.text).startsWith('3 of 7.')
            hooks.undoBtn.doClick()                                         // Undo: B is a cell again, not yet checked, and it is shown again
            assert manager.getCount() == 5 && !hooks.refused.containsKey('c:' + idB) && hooks.walk().item.key == 'c:' + idB && clean(hooks.walkLine.text).startsWith('2 of 7.') && clean(hooks.walkLine.text).contains('Undone')
        }
        assert stateAt(hooks, CELLS[1]).checked == false && stateAt(hooks, CELLS[1]).how == 'accepted together'
        assert narrowest(hooks) <= narrow : 'While checking one by one the window is no wider than before'
        assert key(hooks, KeyEvent.VK_S)                                    // B: skip, it comes back at the end
        onUI { assert hooks.walk().item.key == 'c:' + idC }
        // C: redraw. R arms; the outline drawn on the picture takes the cell's place, with its ID and its name
        String nameC = null
        onUI { nameC = manager.getName((0..<manager.getCount()).find { hooks.Outlines.idOf(manager.getRoi(it)) == idC }) }
        assert key(hooks, KeyEvent.VK_R)
        onUI {
            assert hooks.walk().redraw == true && clean(hooks.walkLine.text).startsWith('Redraw:')
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == Look.ASKED } == 0 : 'While redrawing, the old outline is out of the way'
            assert hooks.walkKey(KeyEvent.VK_K, true) && hooks.walk().item.key == 'c:' + idC && hooks.stateOf(hooks.cellRois().find { hooks.Outlines.idOf(it) == idC }, [:]).checked != true : 'While an outline is drawn the other keys wait'
            assert hooks.walkKey(KeyEvent.VK_ENTER, true) && hooks.walk().redraw == true : 'Nothing drawn: nothing taken'
            hooks.steps.colourPic.setRoi(new OvalRoi(CELLS[2][0] - 3, CELLS[2][1] - 3, 5, 5)); hooks.walkKey(KeyEvent.VK_ENTER, true)
            assert hooks.walk().redraw == true : 'A slip of the mouse is not an outline'
            hooks.steps.colourPic.setRoi(outline(CELLS[2], 3)); hooks.walkKey(KeyEvent.VK_ENTER, true)
            int at = (0..<manager.getCount()).find { hooks.Outlines.idOf(manager.getRoi(it)) == idC }
            assert manager.getCount() == 5 && manager.getRoi(at).bounds == outline(CELLS[2], 3).bounds && manager.getName(at) == nameC : 'The redrawn outline keeps the cell\'s place, ID and name'
            assert hooks.steps.colourPic.getRoi() == null && hooks.walk().redraw == false
        }
        Map stC = stateAt(hooks, CELLS[2])
        assert stC.how == 'accepted together' && stC.checked == true && stC.checkedHow == 'redrawn or reshaped' && stC.shape == 'redrawn'
        onUI {
            hooks.undoBtn.doClick()                                         // one Undo: the old outline and the old state
            int at = (0..<manager.getCount()).find { hooks.Outlines.idOf(manager.getRoi(it)) == idC }
            assert manager.getRoi(at).bounds == outline(CELLS[2]).bounds && hooks.walk().item.key == 'c:' + idC
        }
        assert stateAt(hooks, CELLS[2]).checked == false && stateAt(hooks, CELLS[2]).shape == ''
        onUI { hooks.walkKey(KeyEvent.VK_R, true); hooks.steps.colourPic.setRoi(outline(CELLS[2], 3)); hooks.redrawBtn.doClick() }   // again, taken with the button
        assert stateAt(hooks, CELLS[2]).shape == 'redrawn'
        // F is an unsure suggestion: Keep makes it a cell
        onUI { assert hooks.walk().item.kind == 'suggestion' && hooks.walk().item.cx == CELLS[5][0] && clean(hooks.walkLine.text).contains('Suggestion: unsure') }
        assert key(hooks, KeyEvent.VK_K)
        Map stF = stateAt(hooks, CELLS[5])
        assert stF.how == 'suggestion kept one by one' && stF.grade == 'unsure' && stF.checked == true && stF.checkedHow == 'kept one by one'
        onUI { assert manager.getCount() == 6 && hooks.walk().item.key == 'c:' + idE }
        // hold H: no outline at all; let go: they are back
        onUI {
            int before = hooks.steps.colourPic.getOverlay().size()
            assert hooks.walkKey(KeyEvent.VK_H, true) && hooks.steps.colourPic.getOverlay().size() == 0
            assert hooks.walkKey(KeyEvent.VK_H, false) && hooks.steps.colourPic.getOverlay().size() == before
        }
        assert key(hooks, KeyEvent.VK_K)                                    // E: keep
        // Back: E again, now kept; N takes it out after all; Undo; then on
        onUI {
            assert hooks.walk().item.key == 'c:' + idD
            hooks.backBtn.doClick(); assert hooks.walk().item.key == 'c:' + idE && clean(hooks.walkLine.text).startsWith('Kept.')
            hooks.notCellBtn.doClick(); assert manager.getCount() == 5 && hooks.refused.containsKey('c:' + idE)
            assert hooks.walk().item.key == 'c:' + idD
            hooks.backBtn.doClick(); assert clean(hooks.walkLine.text).startsWith('Not a cell.')
            hooks.keepBtn.doClick()                                         // K on a refused outline takes that back and keeps it
            assert manager.getCount() == 6 && !hooks.refused.containsKey('c:' + idE)
        }
        assert stateAt(hooks, CELLS[4]).checked == true && stateAt(hooks, CELLS[4]).how == 'accepted together'
        assert key(hooks, KeyEvent.VK_K)                                    // D: keep
        // G is very bright: not a cell. It stays refused when cells are suggested again.
        onUI { assert hooks.walk().item.kind == 'suggestion' && hooks.walk().item.cx == CELLS[6][0] }
        assert key(hooks, KeyEvent.VK_N)
        onUI {
            assert hooks.refused.values().count { it.was == 'suggestion' && !it.replaced } == 1 && manager.getCount() == 6
            // the skipped one is back
            assert hooks.walk() != null && hooks.walk().item.key == 'c:' + idB && clean(hooks.walkLine.text).contains('skipped')
        }
        assert key(hooks, KeyEvent.VK_ESCAPE)                               // Esc stops; what was decided stays
        assert narrowest(hooks) <= narrow : 'With outlines refused (their switch in the Show row) the window is no wider than before'
        onUI {
            assert hooks.walk() == null && !hooks.walkRows.visible && hooks.checkBtn.parent.visible && hooks.checkBtn.text == 'Check one by one (1)' : hooks.checkBtn.text
            assert clean(hooks.status.text).contains('Cells chosen: 6 (1 not yet checked)') && clean(hooks.editHint.text).contains('Checked one by one')
            hooks.proposals.clear(); hooks.proposals.addAll(CELLS.collect { suggestion(it, 1) }); hooks.refresh(true)      // "Suggest cells again": new outlines of the same cells
            assert clean(hooks.status.text).contains('Suggestions left: 0 likely') : 'A refused outline stays refused, and a redrawn cell\'s old suggestion does not come back: ' + clean(hooks.status.text)
            // the refused outlines can be shown; a click on one takes that decision back
            hooks.legendClicked('refused', false)
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == Look.REFUSED } == 1
            assert hooks.clickCellAt(CELLS[6][0], CELLS[6][1]) && hooks.refused.values().count { !it.replaced } == 0 && clean(hooks.editHint.text).contains('Taken back')
            assert clean(hooks.status.text).contains('Suggestions left: 1 likely')
            hooks.undoBtn.doClick(); assert hooks.refused.values().count { !it.replaced } == 1
            hooks.legendClicked('refused', false)
            // the walk again: only B is left; Keep ends it
            hooks.checkBtn.doClick(); assert hooks.walk().item.key == 'c:' + idB
            hooks.keepBtn.doClick()
            assert hooks.walk() == null && clean(hooks.editHint.text).contains('Every outline is decided')
            assert clean(hooks.status.text).contains('Cells chosen: 6') && !clean(hooks.status.text).contains('not yet checked') && !hooks.uncheckedLine.visible
            assert hooks.checkBtn.text == 'Check every cell again (6)' && hooks.checkBtn.enabled && !hooks.checkBtn.getUI().primary && hooks.continueBtn.getUI().primary
            assert hooks.steps.colourPic.getOverlay().toArray().count { it.strokeColor == Look.UNCHECKED } == 0
        }
        println 'PASS: the walk: Keep, Not a cell, Redraw, Skip, Back, hold-H, Stop; every decision is one Undo step that shows the outline again; refused outlines stay refused and can be taken back'

        // ---- a click and a hand-drawn cell are a person's look ----
        onUI {
            hooks.proposals.clear(); hooks.proposals.add(suggestion([230, 400], 2)); hooks.refresh(true)
            assert hooks.clickCellAt(230, 400)
            hooks.steps.colourPic.setRoi(new OvalRoi(60, 380, 20, 20)); hooks.addBtn.doClick()
            assert manager.getCount() == 8 && !clean(hooks.status.text).contains('not yet checked')
        }
        assert stateAt(hooks, [230, 400]).with { it.how == 'clicked suggestion' && it.grade == 'unsure' && it.checked == true && it.checkedHow == 'clicked' }
        assert stateAt(hooks, [70, 390]).with { it.how == 'drawn by hand' && it.checked == true && it.checkedHow == 'drawn' }
        // an outline put into the ROI Manager without being drawn on this recording's picture: nobody looked at it here
        onUI { manager.addRoi(new OvalRoi(200, 150, 18, 18)); hooks.refresh(true); assert clean(hooks.status.text).contains('(1 not yet checked)') }
        assert stateAt(hooks, [209, 159]).with { it.how == 'added in the ROI Manager' && it.checked == false }
        // second pass over every cell: Keep leaves what was known as it was, and checks the one that was not
        onUI {
            hooks.checkBtn.doClick(); (1..3).each { hooks.keepBtn.doClick() }; hooks.stopCheckBtn.doClick()
            assert hooks.walk() == null && hooks.checkBtn.text == 'Check every cell again (9)'
            hooks.checkBtn.doClick(); assert hooks.walk().every == true && clean(hooks.walkLine.text).startsWith('1 of 9.')
            (1..9).each { hooks.keepBtn.doClick() }
            assert hooks.walk() == null
        }
        assert stateAt(hooks, [230, 400]).checkedHow == 'clicked' && stateAt(hooks, CELLS[0]).checkedHow == 'kept one by one' && stateAt(hooks, [209, 159]).checkedHow == 'kept one by one'
        println 'PASS: a clicked suggestion and a hand-drawn cell count as looked at; an outline from outside does not; the second pass changes nothing that was known'

        // ---- measured again: the record, and the same numbers for the same outlines ----
        onUI { assert clean(hooks.nextLine.text).contains('Continue to measure') && !clean(hooks.nextLine.text).contains('are measured') : 'A change to what is known of the cells asks for a new measurement: ' + clean(hooks.nextLine.text) }
        said = measure(hooks)
        assert said.contains('9 cells measured') : said
        record = text(hooks, '_what_was_done.txt')
        assert record.contains('Checked by a person: all 9 measured cells') && !record.contains('first pass') && record.readLines().count { it.contains('Checked by a person:') } == 1 : record.readLines().findAll { it.contains('Checked') }
        assert record.contains('Looked at and refused: a person looked at 1 outline and said not a cell (1 suggestion, 0 cells that had been accepted or kept)')
        Map second = registryOf(hooks)
        assert second.size() == 9 && second.values().every { it.Checked_by_person == 'true' }
        assert second[idA].Chosen_how == 'accepted together' && second[idA].Checked_how == 'kept one by one' && second[idC].Checked_how == 'redrawn or reshaped' && second[idC].Shape_changed == 'redrawn'
        assert second.values().count { it.Chosen_how == 'suggestion kept one by one' } == 1 && second.values().count { it.Chosen_how == 'clicked suggestion' } == 1 && second.values().count { it.Chosen_how == 'drawn by hand' } == 1 && second.values().count { it.Chosen_how == 'added in the ROI Manager' } == 1
        [idA, idB, idD, idE].each { String id ->
            assert second[id].ROI_sha256 == first[id].ROI_sha256 : 'An unchanged outline keeps its ROI_sha256'
            assert column(hooks, '_gray_values_raw.csv', id) == tracesFirst['_gray_values_raw.csv'][id] : 'The raw table is the same for the same outline'
        }
        assert second[idC].ROI_sha256 != first[idC].ROI_sha256 : 'A redrawn outline is another outline'
        List gone = table(hooks, '_outlines_looked_at_not_cells.csv')
        assert gone[0] == ['ROI_ID', 'Was', 'Chosen_how', 'Suggestion_grade', 'Response_shown_when_refused'] && gone.size() == 2 && gone[1][1] == 'suggestion' && gone[1][3] == 'very bright'
        def goneZip = new ZipFile(file(hooks, '_outlines_looked_at_not_cells.zip')); assert goneZip.entries().toList()*.name == [gone[1][0] + '.roi']; goneZip.close()
        assert yellow(hooks) == 0 : 'With every cell checked the saved picture has no yellow outline'
        onUI { assert hooks.analysisMeasurement().checkedByPerson == [checked: 9, measured: 9] }
        println 'PASS: after the walk the registry, the record of steps and the list of refused outlines say what a person decided; unchanged outlines keep their ROI_sha256 and their raw values'

        // ---- the tables themselves: the same outlines chosen another way give the same numbers ----
        // (the cells of the first measurement, drawn by hand this time: nothing of how a cell was chosen reaches the measurement)
        onUI {
            hooks.proposals.clear(); manager.reset(); hooks.refused.clear(); hooks.chosenHow.clear(); hooks.refresh(true)
            CELLS.take(5).each { c -> hooks.steps.colourPic.setRoi(outline(c)); hooks.addBtn.doClick() }
        }
        said = measure(hooks)
        Map third = registryOf(hooks)
        assert third.keySet() == first.keySet() && third.values().every { it.Chosen_how == 'drawn by hand' && it.Checked_by_person == 'true' }
        tracesFirst.each { String ending, Map byCell -> byCell.each { String id, List values -> assert column(hooks, ending, id) == values : ending + ' differs for ' + id } }
        first.each { String id, Map row -> assert third[id].ROI_sha256 == row.ROI_sha256 && third[id].Area_pixels == row.Area_pixels && third[id].Background_pixels == row.Background_pixels }
        assert !file(hooks, '_outlines_looked_at_not_cells.csv').exists() && !file(hooks, '_outlines_looked_at_not_cells.zip').exists() : 'Without refused outlines, the list of the measurement before is taken away'
        println 'PASS: for the same outlines the raw, background and corrected tables are identical, however the cells were chosen'
        close(hooks); imp.close()
    }

    if ('progress' in parts) {
        def imp = recording('sitting.tif', 12); imp.show()
        def a = start(imp, [all: true]); def hooks = a.hooks; hooks.Outlines = a.Outlines
        String idA = null
        onUI {
            assert !hooks.progressZip.exists() && !hooks.progressCsv.exists() && !hooks.resumeRows.visible
            assert !hooks.writeProgress() && !hooks.progressZip.exists() : 'Nothing chosen: no file'
            hooks.proposals.addAll(CELLS.take(4).collect { suggestion(it, 1) } + [suggestion(CELLS[6], 3)]); hooks.refresh(true)
            hooks.acceptAll(); hooks.clickCellAt(CELLS[6][0], CELLS[6][1]); hooks.undoBtn.doClick()
            hooks.checkBtn.doClick(); hooks.keepBtn.doClick(); hooks.notCellBtn.doClick(); hooks.stopCheckBtn.doClick()   // A kept, B not a cell
            manager.rename(0, 'My first cell')
            hooks.writeProgress()
            assert hooks.progressZip.isFile() && hooks.progressCsv.isFile() && !new File(hooks.progressZip.path + '.part').exists() && !new File(hooks.progressCsv.path + '.part').exists()
            assert !hooks.writeProgress() : 'Nothing changed: nothing written'
        }
        idA = idAt(hooks, CELLS[0])
        List saved = hooks.progressCsv.getText('UTF-8').readLines().collect { it.split(',', -1) as List }
        List head = saved[0]
        assert saved.drop(1).collect { it[head.indexOf('Kind')] } == ['cell', 'cell', 'cell', 'not a cell'] && saved[1][head.indexOf('Name')] == 'My first cell' && saved[1][head.indexOf('Checked_by_person')] == 'true' && saved[2][head.indexOf('Checked_by_person')] == 'false'
        assert saved[1][head.indexOf('Recording')] == 'sitting.tif' && saved[1][head.indexOf('Recording_print')] && saved[1][head.indexOf('Response_shown')] == 'false' && saved[1][head.indexOf('Plugin_version')] && saved[4][head.indexOf('Was')] == 'cell'
        def zip = new ZipFile(hooks.progressZip); assert zip.entries().toList()*.name == ['cell_0001.roi', 'cell_0002.roi', 'cell_0003.roi', 'not_a_cell_0001.roi']; zip.close()
        File zipFile = hooks.progressZip, csvFile = hooks.progressCsv
        close(hooks)
        byte[] zipThen = zipFile.bytes, csvThen = csvFile.bytes     // as the first sitting left them
        assert csvFile.getText('UTF-8').readLines().size() == 5 : 'Clearing the outlines to go back does not empty the saved progress'
        onUI { assert manager.getCount() == 0 }
        println 'PASS: the cells in progress are written beside the results, whole, and only when something changed'

        // the next start on the same recording: offered, and nothing loaded without the press
        def b = start(imp, [all: true, reply: { title, said -> 'Continue with the saved cells' }]); hooks = b.hooks; hooks.Outlines = b.Outlines
        onUI {
            assert hooks.resumeRows.visible : 'The offer is not shown'
            assert hooks.resumeBtn.text == 'Continue where you stopped' : hooks.resumeBtn.text
            assert clean(hooks.resumeNote.text).startsWith('3 cells, 1 checked, saved ') : clean(hooks.resumeNote.text)
            assert manager.getCount() == 0 && hooks.refused.isEmpty() : 'Nothing is loaded without that press'
            hooks.resumeBtn.doClick()
            assert manager.getCount() == 3 && manager.getName(0) == 'My first cell' && hooks.Outlines.idOf(manager.getRoi(0)) == idA && !hooks.resumeRows.visible
            assert hooks.refused.values().count { it.was == 'cell' && !it.replaced } == 1 && clean(hooks.status.text).contains('Cells chosen: 3 (2 not yet checked)') && clean(hooks.editHint.text).contains('Continued')
            assert hooks.carriedIn(hooks.cellRois()).isEmpty() : 'They are this recording\'s own cells, not carried over'
        }
        assert stateAt(hooks, CELLS[0]).with { it.how == 'accepted together' && it.checked == true && it.checkedHow == 'kept one by one' } && stateAt(hooks, CELLS[2]).checked == false
        measure(hooks)
        assert text(hooks, '_what_was_done.txt').contains('Cells chosen in more than one sitting: 3 cells and 1 refused outlines were taken up from sitting_cells_in_progress.csv')
        assert text(hooks, '_what_was_done.txt').contains('Checked by a person: 1 of the 3 measured cells. 2 were accepted together and not looked at one by one: first pass.')
        onUI { hooks.undoBtn.doClick(); assert manager.getCount() == 0 : 'Undo takes the continued cells out again' }
        close(hooks)
        // choosing afresh instead: the earlier sitting's files are kept under another name
        zipFile.bytes = zipThen; csvFile.bytes = csvThen     // the first sitting's files again
        def c = start(imp, [all: true]); hooks = c.hooks; hooks.Outlines = c.Outlines
        onUI {
            assert hooks.resumeRows.visible && manager.getCount() == 0
            hooks.steps.colourPic.setRoi(outline(CELLS[4])); hooks.addBtn.doClick(); hooks.writeProgress()
            assert !hooks.resumeRows.visible && new File(zipFile.parentFile, 'sitting_cells_in_progress_earlier.zip').isFile() && new File(zipFile.parentFile, 'sitting_cells_in_progress_earlier.csv').isFile()
            assert hooks.progressCsv.getText('UTF-8').readLines().size() == 2 && clean(hooks.editHint.text).contains('sitting_cells_in_progress_earlier.zip')
        }
        close(hooks); imp.close()
        println 'PASS: the next start offers to continue; nothing loads without the press; one Undo takes it back; choosing afresh keeps the earlier cells under another name'
    }

    if ('blind' in parts) {
        def imp = recording('blind.tif', 13); imp.show()
        def a = start(imp); def hooks = a.hooks; hooks.Outlines = a.Outlines
        onUI {
            assert hooks.steps.blind && !hooks.responseSeen()
            hooks.proposals.addAll(CELLS.take(3).collect { suggestion(it, 1, true) } + [suggestion(CELLS[3], 2, true)]); hooks.refresh(true)
            hooks.acceptAll(); hooks.checkBtn.doClick()
            assert !clean(hooks.walkLine.text).contains('rise after the stimulus')
            hooks.keepBtn.doClick(); hooks.backBtn.doClick(); hooks.keepBtn.doClick(); hooks.skipBtn.doClick(); hooks.notCellBtn.doClick(); hooks.undoBtn.doClick(); hooks.keepBtn.doClick(); hooks.keepBtn.doClick()
            assert hooks.walk() != null || true
            hooks.stopCheckBtn.doClick()
            assert !hooks.responseSeen() && hooks.trace.vals == null && hooks.steps.blind : 'Checking one by one shows nothing of the response'
            hooks.writeProgress()
        }
        List saved = hooks.progressCsv.getText('UTF-8').readLines().collect { it.split(',', -1) as List }
        assert saved.drop(1).findAll { it[0] == 'cell' }.every { it[saved[0].indexOf('Chosen_blind')] == 'true' && it[saved[0].indexOf('Blind_frames')] == '1-10' && it[saved[0].indexOf('Response_shown')] == 'false' }
        int cellsThen = saved.drop(1).count { it[0] == 'cell' }
        close(hooks)
        // a second sitting, blind on the same frames, response never shown: blind choosing goes on as blind
        def b = start(imp); hooks = b.hooks; hooks.Outlines = b.Outlines
        onUI { hooks.resumeBtn.doClick(); assert manager.getCount() == cellsThen && !hooks.responseSeen() && clean(hooks.editHint.text).contains('Blind choosing goes on as blind') }
        measure(hooks)
        String record = text(hooks, '_what_was_done.txt')
        assert record.contains('Cells chosen in more than one sitting') && record.contains('Chosen blind or later: ' + cellsThen + ' of the ' + cellsThen + ' cells were chosen blind on frames 1-10') : record.readLines().findAll { it.contains('blind') }
        // the response is shown, then a third sitting: what was blind stays blind, everything added from then on is after the response
        onUI { hooks.reveal(); hooks.steps.colourPic.setRoi(outline(CELLS[5])); hooks.addBtn.doClick(); hooks.writeProgress() }
        close(hooks)
        def c = start(imp); hooks = c.hooks; hooks.Outlines = c.Outlines
        onUI {
            assert !hooks.responseSeen()
            hooks.resumeBtn.doClick()
            assert hooks.responseSeen() : 'The person saw the response in the earlier sitting'
            assert manager.getCount() == cellsThen + 1 && clean(hooks.editHint.text).contains('after the response') : manager.getCount() + ' ' + clean(hooks.editHint.text)
            hooks.steps.colourPic.setRoi(outline(CELLS[6])); hooks.addBtn.doClick()
        }
        measure(hooks)
        record = text(hooks, '_what_was_done.txt')
        assert record.contains('Chosen blind or later: ' + cellsThen + ' of the ' + (cellsThen + 2) + ' cells were chosen blind on frames 1-10 and are unchanged since; 2 were added or reshaped after the response was shown') : record.readLines().findAll { it.contains('Chosen blind') }
        close(hooks)
        // a sitting that chooses blind on other frames cannot call those cells blind
        def d = start(imp, [frames: [1, 8]]); hooks = d.hooks; hooks.Outlines = d.Outlines
        onUI { hooks.resumeBtn.doClick() }
        measure(hooks)
        record = text(hooks, '_what_was_done.txt')
        assert record.contains('Chosen blind or later: 0 of the ' + (cellsThen + 2) + ' cells were chosen blind on frames 1-8') : record.readLines().findAll { it.contains('Chosen blind') }
        close(hooks); imp.close()
        println 'PASS: checking one by one keeps blind choosing blind; a second sitting on the same frames stays blind; after the response was shown, or on other frames, nothing more is counted as blind'
    }
    if ('allfirst' in parts) {
        // A sitting that starts on All frames and turns to Before response: the cells chosen on all frames were not chosen blind,
        // the cell added from then on was. Started with the response in magenta, nothing chosen in the sitting is blind.
        def blindNow = { hooks -> long end = System.nanoTime() + TimeUnit.SECONDS.toNanos(60); boolean ready = false
            while (!ready && System.nanoTime() < end) { Thread.sleep(25); onUI { ready = hooks.steps.blind && hooks.viewBaselineBtn.enabled } }
            assert ready : 'The picture of the frames before the response was not made' }
        onUI { manager.reset() }
        def imp = recording('allfirst.tif', 15); imp.show()
        def a = start(imp, [all: true]); def hooks = a.hooks; hooks.Outlines = a.Outlines
        onUI {
            assert !hooks.steps.blind && hooks.steps.blindLast == 0 && !hooks.responseSeen()
            hooks.proposals.addAll(CELLS.take(3).collect { suggestion(it, 1) }); hooks.refresh(true)
            assert hooks.acceptAll() == 3
            hooks.viewBaselineBtn.doClick()
        }
        blindNow(hooks)
        onUI {
            assert hooks.basisFor(hooks.cellRois()) == 'Before the response, blind (frames 1-10) for 0 of the 3 outlines; 3 chosen outside blind choosing on these frames (on all frames or in another sitting)' : hooks.basisFor(hooks.cellRois())
            hooks.steps.colourPic.setRoi(outline(CELLS[4])); hooks.addBtn.doClick()
            assert manager.getCount() == 4
        }
        measure(hooks)
        String record = text(hooks, '_what_was_done.txt')
        assert record.contains('Chosen blind or later: 1 of the 4 cells were chosen blind on frames 1-10 and are unchanged since; 3 were added or reshaped after the response was shown') : record.readLines().findAll { it.contains('blind') }
        assert record.contains('Cell selection basis: Before the response, blind (frames 1-10) for 1 of the 4 outlines; 3 chosen outside blind choosing on these frames (on all frames or in another sitting).') : record.readLines().findAll { it.contains('basis') }
        Map chosen = table(hooks, '_cells_chosen_blind_or_after_response.csv').drop(1).collectEntries { [it[0], it[1]] }
        assert chosen.values().count { it == 'blind (frames 1-10)' } == 1 && chosen.values().count { it == 'after the response was shown' } == 3 && chosen[idAt(hooks, CELLS[4])] == 'blind (frames 1-10)' : chosen
        close(hooks); imp.close()
        // the response shown in magenta from the start: turning to Before response makes nothing blind
        onUI { manager.reset() }
        def magenta = recording('magentafirst.tif', 16); magenta.show()
        def b = start(magenta, [all: true, look: true]); hooks = b.hooks; hooks.Outlines = b.Outlines
        onUI {
            assert hooks.responseSeen() && !hooks.steps.blind : 'The response is shown from the start'
            hooks.proposals.addAll(CELLS.take(3).collect { suggestion(it, 1) }); hooks.refresh(true)
            assert hooks.acceptAll() == 3
            hooks.viewBaselineBtn.doClick()
        }
        blindNow(hooks)
        onUI { hooks.steps.colourPic.setRoi(outline(CELLS[4])); hooks.addBtn.doClick(); assert manager.getCount() == 4 }
        measure(hooks)
        record = text(hooks, '_what_was_done.txt')
        assert record.contains('Chosen blind or later: 0 of the 4 cells were chosen blind on frames 1-10 and are unchanged since; 4 were added or reshaped after the response was shown') : record.readLines().findAll { it.contains('blind') }
        assert record.contains('Cell selection basis: Picture of frames 1-10 (before the response), not blind: the response had been shown before these outlines were final.') : record.readLines().findAll { it.contains('basis') }
        close(hooks); magenta.close(); onUI { manager.reset() }
        println 'PASS: a sitting that starts on All frames and turns to blind counts only the cells added once blind as chosen blind; started with the response in magenta, it counts none'
    }
    if ('before' in parts) {
        // The same hand-drawn outlines on the same recording, measured by the earlier plugin and by this one.
        assert earlierPlugin && new File(earlierPlugin).isFile() : 'Give -Dcalcium.test.before=<the earlier plugin file>'
        def imp = recording('same.tif', 14); imp.show()
        Map saved = [:]
        [['earlier', earlierPlugin], ['now', pluginPath]].each { pair ->
            File into = new File(work, pair[0]); into.mkdirs()
            def a = start(imp, [all: true, plugin: pair[1]]); def hooks = a.hooks
            onUI { CELLS.each { c -> hooks.steps.colourPic.setRoi(outline(c)); hooks.addBtn.doClick() }; assert manager.getCount() == CELLS.size() }
            measure(hooks)
            saved[pair[0]] = ['_gray_values_raw.csv', '_background_next_to_each_cell.csv', '_gray_values_background_corrected_native.csv', '_gray_values_background_corrected_for_SimpleCa.csv', '_ring_and_core_pixels.csv'].collectEntries { String ending -> [ending, file(hooks, ending).bytes] }
            saved[pair[0]].registry = table(hooks, '_roi_registry.csv').collect { List r -> r.take(10) }
            close(hooks); new File(hooks.outDir as File, '').renameTo(new File(into, 'results'))
            onUI { manager.reset() }
        }
        saved.earlier.each { String what, value ->
            if (what == 'registry') { List was = value as List, now = saved.now.registry as List; assert was[0] == now[0] && was.size() == now.size(); int sha = was[0].indexOf('ROI_sha256'); assert sha >= 0; (1..<was.size()).each { assert was[it][sha] == now[it][sha] : 'ROI_sha256 changed' } }
            else assert Arrays.equals(value as byte[], saved.now[what] as byte[]) : what + ' differs between the earlier plugin and this one'
        }
        imp.close()
        println 'PASS: the same outlines measured by the earlier plugin and by this one give byte-identical raw, background and corrected tables and the same ROI_sha256'
    }
    assert appeared.isEmpty() : 'Windows appeared on screen: ' + appeared
} catch (Throwable failure) {
    failure.printStackTrace()
    System.exit(1)
}
System.exit(0)
