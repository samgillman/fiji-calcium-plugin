// Exercise the real Step 2 controls and canvas listeners against a native ROI Manager.
import java.awt.event.KeyEvent as K
import ij.*
import ij.gui.*
import ij.plugin.frame.RoiManager
import ij.process.ColorProcessor
import javax.swing.*
import java.awt.Color
import java.awt.event.MouseEvent

def source = new File('scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy').getText('UTF-8')
def loader = new GroovyClassLoader(getClass().classLoader)
loader.parseClass(source)
def imports = source.substring(source.indexOf('import groovy.'), source.indexOf('@CompileStatic'))
def construction = source.substring(source.indexOf('def GRADE_TEXT ='), source.indexOf('if (!testGui) { def scr'))
def logic = source.substring(source.indexOf('def lastKey ='), source.indexOf('def findCellposePython ='))
def listeners = source.substring(source.indexOf('def updateEditHint ='), source.indexOf('showCellposeState(null)\nsetupBtn'))
def onUI = { Closure c -> SwingUtilities.invokeAndWait(c as Runnable) }
def ui, manager, picture, imagej, pluginMouse
def cells = [new OvalRoi(60,60,30,30), new OvalRoi(120,60,30,30), new OvalRoi(180,60,30,30)]
def counts = { -> manager.getCount() }
def click = { int x, int y, int button = MouseEvent.BUTTON1, int drag = 0, int clicks = 1 ->
    onUI {
        def canvas = picture.getCanvas()
        def pressed = new MouseEvent(canvas, MouseEvent.MOUSE_PRESSED, System.currentTimeMillis(), 0, x,y,clicks,false,button)
        def released = new MouseEvent(canvas, MouseEvent.MOUSE_RELEASED, System.currentTimeMillis(), 0, x+drag,y,clicks,false,button)
        if (button == MouseEvent.BUTTON1) { canvas.dispatchEvent(pressed); canvas.dispatchEvent(released) }
        else {
            // Exercise the actual plugin guard without opening ImageJ's unrelated native popup,
            // which waits for human dismissal on Windows and blocks a synthetic event dispatch.
            pluginMouse.mousePressed(pressed); pluginMouse.mouseReleased(released)
        }
    }
    onUI {} // drain the actual listener's invokeLater
}
try {
    onUI {
        imagej = new ImageJ(ImageJ.NO_SHOW)
        picture = new ImagePlus('Cell editing regression',new ColorProcessor(280,180))
        def pixels = picture.getProcessor().getPixels()
        for (int y=0;y<180;y++) for(int x=0;x<280;x++) pixels[y*280+x] = x < 100 ? 0x00a000 : (x < 170 ? 0xff00ff : 0xffff00)
        picture.show(); picture.getCanvas().setMagnification(1d)
        def originalMouseListeners = picture.getCanvas().getMouseListeners() as List
        manager = new RoiManager(false)
        manager.runCommand(picture,'Show None')
        def steps = new Expando(n:300,found:false,onset:0,colourPic:picture,movie:picture,respDiff:null)
        steps.nearEdge = { r -> r.bounds.x < 40 }
        steps.backgrounds = { rois -> rois.collect { [0] as int[] } as int[][] }
        steps.traceOf = { r, rois -> [1d,2d,1d] as double[] }
        def binding = new Binding(imp:picture,steps:steps,look:false,rm:manager,testGui:true,outDir:new File('build/results/cells').absoluteFile)
        ui = new GroovyShell(loader,binding).evaluate(imports + construction.replace('frame.setAlwaysOnTop(true)','frame.setAlwaysOnTop(false)') +
            '\nhiddenKinds.add("background")\n' + logic + listeners +
            '\nreturn [frame:frame, progress:detectionProgress, proposals:proposals, refresh:refresh, click:clickCellAt, remove:removeBtn, undo:undoBtn, mode:removeMode, hint:editHint, hidden:hiddenKinds, edge:edgeBox, add:addBtn, oval:ovalBtn, free:freeBtn, acceptAll:acceptAll, acceptUnsure:acceptUnsure, accept:acceptAllBtn, nextLine:nextLine, edits:cellEdits, status:status, check:checkBtn, stop:stopCheckBtn, walkRows:walkRows, walk:{ -> walk }, walkKeys:walkKeys, walkLine:walkLine, states:chosenHow]')
        def installed = picture.getCanvas().getMouseListeners().findAll { !originalMouseListeners.contains(it) }
        assert installed.size() == 1
        pluginMouse = installed.first()
        ui.frame.visible = true
        IJ.setTool('oval')
        cells.eachWithIndex { r,i -> manager.addRoi(r); manager.rename(i,'Cell '+(i+1)) }
        ui.hidden.addAll(['g0', 'g1', 'g2', 'g3'])   // no suggestions on the picture
        ui.refresh(true)
        assert !ui.status.text.contains('Exception') : ui.status.text
    }
    // Regression: a real click on a manual cell selects its ROI even without suggestions.
    click(135,75)
    onUI {
        assert manager.selectedIndex == 1 : 'Picture click did not select the accepted cell'
        assert picture.getRoi() == null : 'Yellow editing handles obscure the new outline'
        ui.remove.doClick()
        assert counts() == 2 && manager.getName(1) == 'Cell 3'
        assert ui.undo.enabled
        ui.undo.doClick()
        assert counts() == 3 && (0..<3).collect { manager.getName(it) } == ['Cell 1','Cell 2','Cell 3']
        assert manager.getRoi(1).bounds == cells[1].bounds
        ui.remove.doClick() // no selection must never delete all cells
        assert counts() == 3
        ui.mode.doClick()
    }
    click(75,75)
    click(195,75)
    onUI {
        assert counts() == 1 && manager.getName(0) == 'Cell 2'
        ui.undo.doClick(); ui.undo.doClick()
        assert (0..<3).collect { manager.getName(it) } == ['Cell 1','Cell 2','Cell 3']
        assert ui.mode.selected
    }
    click(10,150) // empty space
    click(75,75,MouseEvent.BUTTON3) // context click
    click(75,75,MouseEvent.BUTTON1,10) // drawing drag
    click(75,75,MouseEvent.BUTTON1,0,2) // second event of double click
    onUI { assert counts() == 3 }
    println 'PASS: actual canvas selection, direct removals, original-order undo, empty/right/drag/double click guards'

    onUI {
        ui.proposals << [roi:new OvalRoi(120,120,30,30),cx:135,cy:135,grade:1,edge:false,ev:[1,900,0,0,1,0,0,0] as double[]]
        ui.hidden.removeAll(['g0', 'g1', 'g2', 'g3'])
    }
    click(135,135)
    onUI { assert counts() == 3 : 'Removal mode accepted a suggestion'; ui.mode.doClick() }
    click(135,135)
    onUI {
        assert counts() == 4
        // The suggestion a person clicked is white. The three outlines put into the ROI Manager without being drawn on this
        // picture were looked at by nobody here: yellow, not yet checked.
        def notChecked = loader.loadClass('CalciumCellAppearance').UNCHECKED
        assert picture.getOverlay().toArray().count { it.strokeColor == Color.white } == 1
        assert picture.getOverlay().toArray().count { it.strokeColor == notChecked } == 3
        assert ui.status.text.contains('Cells chosen: 4</b>') && ui.status.text.contains('(3 not yet checked)') : ui.status.text
        ui.undo.doClick(); assert counts() == 3
        assert ui.acceptAll() == 1 && counts() == 4
        ui.undo.doClick(); assert counts() == 3
        ui.mode.doClick(); ui.oval.doClick(); assert !ui.mode.selected
        ui.mode.doClick(); ui.free.doClick(); assert !ui.mode.selected
        IJ.setTool('oval')
        picture.setRoi(new OvalRoi(200,120,25,25))
        ui.add.doClick(); assert counts() == 4
        ui.undo.doClick(); assert counts() == 3
        manager.setSelectedIndexes([0,2] as int[])
        ui.remove.doClick(); assert counts() == 1
        ui.undo.doClick(); assert counts() == 3
        // Non-area ROIs must not shift targeting or be deleted by cell controls.
        manager.addRoi(new Line(10,10,30,30)); manager.rename(3,'Reference line')
        manager.setSelectedIndexes([1,3] as int[])
        ui.remove.doClick(); assert counts() == 3 && manager.getName(2) == 'Reference line'
        ui.undo.doClick(); assert counts() == 4 && manager.getName(3) == 'Reference line'
        // An external ROI edit invalidates undo instead of erasing the external edit.
        manager.setSelectedIndexes([0] as int[]); ui.remove.doClick()
        manager.addRoi(new Roi(10,100,10,10))
        ui.undo.doClick()
        assert counts() == 4 && ui.hint.text.contains('outside this window')
        assert !ui.undo.enabled
        // Overlapping accepted cells target the smaller outline deterministically.
        manager.reset(); manager.addRoi(new Roi(60,60,60,60)); manager.addRoi(new Roi(70,70,10,10))
        assert ui.edits.hit(75,75) == 1
        ui.mode.doClick(); ui.click(75,75)
        assert counts() == 1 && manager.getRoi(0).bounds.width == 60
        ui.undo.doClick(); assert counts() == 2
    }
    println 'PASS: removal never accepts, undo additions/Accept all, drawing exits removal mode, bulk deletion, non-area ROIs, outside edits, overlapping cells'

    onUI {
        manager.reset()
        // drawn on the picture and added with the ROI Manager's own Add, as a person does: these are the person's cells (white)
        (cells + [new Roi(10,60,20,20)]).each { picture.setRoi((Roi) it.clone()); manager.addRoi(picture.getRoi()) } // the last one: excluded edge cell remains dashed
        picture.deleteRoi()
        ui.proposals.clear(); manager.deselect(); ui.refresh(true)
        def overlay = picture.getOverlay().toArray()
        assert overlay.size() == 8
        (0..<4).each { int i ->
            assert overlay[i*2].strokeColor == Color.black && overlay[i*2+1].strokeColor == Color.white
            assert overlay[i*2].strokeWidth > overlay[i*2+1].strokeWidth
            assert overlay[i*2].bounds == manager.getRoi(i).bounds
            assert overlay[i*2+1].bounds == manager.getRoi(i).bounds
            assert (overlay[i*2+1].stroke.dashArray != null) == (i==3)
        }
        assert picture.getCanvas().showAllList == null : 'ROI Manager yellow outlines cover the plugin overlay'
        def before = picture.getProcessor().getPixels().clone()
        def flattened = picture.flatten()
        def rendered = flattened.getProcessor().getPixels()
        int whites = rendered.toList().count { (it & 0xffffff) == 0xffffff }
        int blacks = rendered.toList().count { (it & 0xffffff) == 0 }
        assert whites > 100
        assert blacks > 100
        assert picture.getProcessor().getPixels() == before : 'Outline rendering changed image pixels'
        new File('build').mkdirs()
        IJ.saveAs(flattened,'PNG','build/cell-outline-contrast.png')
        flattened.close()
        ui.mode.selected = false; ui.click(75,75)
        assert picture.getOverlay().get(1).strokeWidth > overlay[1].strokeWidth : 'Selected cell has no thicker highlight'
        manager.setSelectedIndexes([0,1] as int[]); ui.refresh(false)
        assert picture.getOverlay().get(3).strokeWidth > overlay[3].strokeWidth : 'Adding to the same selection did not refresh its highlight'
    }
    println 'PASS: black/white rendered outlines over green/magenta/yellow, edge dashes, selected highlight, original geometry and pixels preserved'

    // "Accept unsure too": once no likely outline is left, the same button takes every unsure outline still on offer, as one
    // change that Undo takes back. Not taken: very bright ones, unsure ones at the edge (the box is ticked), and an unsure one
    // that overlaps an accepted cell.
    onUI {
        manager.reset(); manager.deselect(); ui.mode.selected = false; ui.edge.selected = true
        def suggestion = { int x, int y, int grade -> def r = new OvalRoi(x, y, 24, 24); [roi:r, cx:x + 12, cy:y + 12, grade:grade, edge:r.bounds.x < 40, ev:[grade,450,0,0,1,0,0,0] as double[]] }
        ui.proposals.clear()
        ui.proposals.addAll([suggestion(60,20,1), suggestion(100,20,1),      // likely
            suggestion(60,60,2), suggestion(100,60,2), suggestion(140,60,2),   // unsure, on offer
            suggestion(10,100,2),                                              // unsure, at the edge: not shown, not taken
            suggestion(64,24,2),                                               // unsure, on a likely outline: not on offer once that one is a cell
            suggestion(180,100,3)])                                            // very bright: never taken in one go
        ui.refresh(true)
        assert ui.accept.text == 'Accept likely (2)' && ui.accept.enabled && ui.nextLine.text.contains('Accept likely (2)')
        assert ui.acceptAll() == 2 && counts() == 2
        // the same button, now for the unsure ones; it is offered, not asked for: never the blue button
        assert ui.accept.text == 'Accept unsure too (3)' && ui.accept.enabled && !ui.accept.getUI().primary : ui.accept.text
        // cells accepted together have not been looked at one by one: the next step names the walk (2 cells + 3 unsure + 1 very bright outline)
        assert ui.accept.toolTipText.contains('unsure') && ui.nextLine.text.contains('Check one by one (6)') && ui.nextLine.text.contains('Accept unsure too (3)') : ui.nextLine.text
        assert ui.status.text.contains('Cells chosen: 2</b>') && ui.status.text.contains('(2 not yet checked)') : ui.status.text
        assert ui.status.text.contains('3 unsure') && ui.status.text.contains('1 very bright')
        assert ui.acceptUnsure() == 3 && counts() == 5
        assert (0..<5).collect { manager.getRoi(it).bounds.y }.sort() == [20, 20, 60, 60, 60] : 'likely and unsure outlines only: neither the edge one, the overlapping one nor the very bright one'
        assert ui.accept.text == 'Accept likely (0)' && !ui.accept.enabled && ui.status.text.contains('0 unsure') && ui.status.text.contains('1 very bright')
        // one Undo takes the unsure ones back, the next one the likely ones
        ui.undo.doClick(); assert counts() == 2 && ui.accept.text == 'Accept unsure too (3)'
        ui.undo.doClick(); assert counts() == 0 && ui.accept.text == 'Accept likely (2)'
        // with the edge box unticked the unsure outline at the edge is offered and taken too
        ui.edge.selected = false; ui.refresh(true)
        assert ui.acceptAll() == 2 && ui.accept.text == 'Accept unsure too (4)' && ui.acceptUnsure() == 4 && counts() == 6
        ui.undo.doClick(); ui.undo.doClick(); ui.edge.selected = true; ui.proposals.clear(); ui.refresh(true)
        // nothing likely to begin with: the unsure ones can still be taken
        ui.proposals.addAll([suggestion(60,60,2), suggestion(100,60,2)]); ui.refresh(true)
        assert ui.accept.text == 'Accept unsure too (2)' && ui.accept.enabled && ui.acceptUnsure() == 2 && counts() == 2
    }
    println 'PASS: Accept unsure too takes the unsure outlines on offer in one undoable change; edge, overlapping and very bright ones stay out'

    // Check one by one on the real picture window: the outline asked about is shown enlarged in the middle; the keys are taken
    // before Fiji sees them, from the picture and from the plugin window, and from the picture no key at all reaches Fiji.
    onUI {
        def canvas = picture.getCanvas()
        def press = { java.awt.Component at, int code, char c = K.CHAR_UNDEFINED -> ui.walkKeys.dispatchKeyEvent(new K(at, K.KEY_PRESSED, System.currentTimeMillis(), 0, code, c)) }
        def lift = { java.awt.Component at, int code -> ui.walkKeys.dispatchKeyEvent(new K(at, K.KEY_RELEASED, System.currentTimeMillis(), 0, code, K.CHAR_UNDEFINED)) }
        assert counts() == 2 && ui.check.text == 'Check one by one (2)' && ui.check.enabled : ui.check.text
        def whole = new java.awt.Rectangle(canvas.getSrcRect()); double zoom = canvas.getMagnification()
        assert !press(canvas, K.VK_K) : 'Outside the walk no key is taken'
        ui.check.doClick()
        assert ui.walk() != null && ui.walkRows.visible && !ui.check.parent.visible
        def first = ui.walk().shape.bounds, view = canvas.getSrcRect()
        assert view.width < whole.width && view.width >= 160 && view.contains(first) : 'The view is enlarged around the outline: ' + view
        assert Math.abs(view.getCenterX() - first.getCenterX()) <= Math.max(2d, view.width / 2d - first.getCenterX()) + 1 : 'The outline sits in the middle, as far as the picture\'s border allows'
        assert canvas.getMagnification() > zoom
        // keys that would add, move or delete outlines in Fiji do nothing here
        int before = counts(); def boundsBefore = (0..<before).collect { manager.getRoi(it).bounds }
        [[K.VK_T, 't' as char], [K.VK_LEFT, K.CHAR_UNDEFINED], [K.VK_RIGHT, K.CHAR_UNDEFINED], [K.VK_UP, K.CHAR_UNDEFINED], [K.VK_DOWN, K.CHAR_UNDEFINED], [K.VK_BACK_SPACE, K.CHAR_UNDEFINED], [K.VK_DELETE, K.CHAR_UNDEFINED]].each { pair ->
            assert press(canvas, pair[0] as int, pair[1] as char) && lift(canvas, pair[0] as int) : 'A key from the picture reached Fiji during the walk'
        }
        assert ui.walkKeys.dispatchKeyEvent(new K(canvas, K.KEY_TYPED, System.currentTimeMillis(), 0, K.VK_UNDEFINED, 't' as char))
        assert counts() == before && (0..<before).collect { manager.getRoi(it).bounds } == boundsBefore && ui.walk().shape.bounds == first
        // from the plugin window: the walk's keys are taken, other keys and typing into a text field are left alone
        assert !press(ui.frame, K.VK_T, 't' as char) && !press(new JTextField(), K.VK_K, 'k' as char) && !press(new JButton(), K.VK_K, 'k' as char) : 'Keys of another window are not the walk\'s'
        assert !ui.walkKeys.dispatchKeyEvent(new K(ui.frame, K.KEY_PRESSED, System.currentTimeMillis(), K.META_DOWN_MASK, K.VK_K, 'k' as char)) : 'A shortcut stays a shortcut'
        assert press(ui.check, K.VK_K, 'k' as char) && lift(ui.check, K.VK_K) : 'K from the plugin window keeps the outline'
        assert ui.states.values().count { it.checked == true && it.checkedHow == 'kept one by one' } == 1 && ui.walk() != null
        def second = ui.walk().shape.bounds
        assert second != first && canvas.getSrcRect().contains(second) : 'The view follows the next outline'
        assert press(canvas, K.VK_H) && picture.getOverlay().size() == 0 && lift(canvas, K.VK_H) && picture.getOverlay().size() > 0 : 'H held down shows the picture without outlines'
        assert press(canvas, K.VK_ESCAPE)
        assert ui.walk() == null && !ui.walkRows.visible && ui.check.parent.visible && canvas.getSrcRect() == whole && Math.abs(canvas.getMagnification() - zoom) < 1e-9 : 'Stopping gives the picture its view back'
        assert !press(canvas, K.VK_K) && counts() == before
    }
    println 'PASS: Check one by one enlarges the outline asked about, takes its keys before Fiji from the picture and the plugin window, lets no key through from the picture, and restores the view'
} catch (Throwable failure) {
    failure.printStackTrace()
    System.exit(1)
} finally {
    onUI { ui?.progress?.close(); ui?.frame?.dispose(); manager?.close(); picture?.close(); imagej?.dispose() }
}
System.exit(0)
