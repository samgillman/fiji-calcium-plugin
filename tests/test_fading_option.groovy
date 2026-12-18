// "Correct for fading" as a setting of Step 4: off, a draft, its fingerprint and what the engine is given are what they
// were before the option existed; on, the engine is given the name of the method; a recording that cannot have 20 cells is
// refused before anything is written; the page and the Fiji window name the method as the runner does. What the correction
// does to the numbers is tested in tests/test_analysis.R, with the engine itself.
import groovy.json.JsonOutput
import groovy.json.JsonSlurper

def loader = new GroovyClassLoader(getClass().classLoader)
String plugin = new File('scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy').getText('UTF-8')
loader.parseClass(plugin)
def Protocol = loader.loadClass('CalciumResponseProtocol'), Settings = loader.loadClass('CalciumAnalysisSettings')
def slurp = new JsonSlurper()
def copy = { Map p -> slurp.parseText(JsonOutput.toJson(p)) as Map }
def work = new File('build/test-output/fading-option').absoluteFile; work.deleteDir(); work.mkdirs()
def data = [frames: 300, hz: 1d, baselineStart: 1, baselineEnd: 20, recording: 'rec', folder: work]
String method = 'typical_fade_scaled_per_cell'
assert Settings.FADING == 'fading_correction' && Settings.FADING_METHOD == method

// one name for the method in the runner, the plugin and the page
String runner = new File('analysis/runner.R').getText('UTF-8'), page = new File('web/step4.js').getText('UTF-8'), html = new File('web/step4.html').getText('UTF-8')
assert runner.contains("FADING_METHOD <- '" + method + "'") && runner.contains("setting('fading_correction')")
assert page.contains("const FADING_METHOD = '" + method + "';") && page.contains('draft.values.fading_correction = FADING_METHOD') && page.contains('delete draft.values.fading_correction')
assert html.contains('id="fading-correction"') && html.contains('Correct for fading (provisional)') && Settings.FADING_LABEL == 'Correct for fading (provisional)'
// the tick box is inside the fold "More settings", not on the first screen
int fold = html.indexOf('<details'), box = html.indexOf('id="fading-correction"')
assert html.substring(0, box).lastIndexOf('<details') > html.substring(0, box).lastIndexOf('</details>') : 'the tick box is inside a fold'
println 'PASS: the runner, the plugin and the page name one method; the tick box is inside a fold'

// off: nothing of the option anywhere
Map off = Settings.draft(data)
assert !off.values.containsKey('fading_correction') && !Settings.fading(off)
Map givenOff = Settings.check(off.values, Protocol.forPage(copy(off.protocol)), true, data, [:], true)
assert !givenOff.containsKey('fading_correction') : 'off: the engine is told nothing about fading'
String printOff = Settings.fingerprint(off)
// a key that is not the method's name is dropped, as an unticked box is
[false, null, '', 'something_else'].each { value ->
    Map odd = copy(off); odd.values.fading_correction = value
    assert !Settings.tidyAutomatic(odd).values.containsKey('fading_correction') && Settings.fingerprint(odd) == printOff : '' + value
}
// on: the method's name, in the draft, the fingerprint and what the engine is given
Map on = copy(off); on.values.fading_correction = method
assert Settings.fading(Settings.tidyAutomatic(on)) && on.values.fading_correction == method
assert Settings.fingerprint(on) != printOff : 'ticking the box is a change of the settings: the page asks for a new run'
Map givenOn = Settings.check(on.values, Protocol.forPage(copy(on.protocol)), true, data, [:], true)
assert givenOn.fading_correction == method && givenOn.findAll { k, v -> k != 'fading_correction' } == givenOff : 'on: one more line for the engine, nothing else changed'
Map ticked = copy(off); ticked.values.fading_correction = true
assert Settings.tidyAutomatic(ticked).values.fading_correction == method
// the automatic marks are still kept apart from the engine, with or without the correction
Map both = copy(on); both.values.automatic_marks = true
assert Settings.fingerprint(both) == Settings.fingerprint(on) && Settings.automaticMarks(both) && Settings.fading(both)
println 'PASS: off, the draft, its fingerprint and the engine\'s settings are unchanged; on, the engine is given the method by name'

// fewer than 20 cells: refused before the run, in words that say what to do
Map few = new LinkedHashMap(data); few.names = (1..19).collect { 'Cell ' + it } as String[]
try { Settings.check(on.values, Protocol.forPage(copy(on.protocol)), true, few, [:], true); assert false : '19 cells cannot give a typical fade' }
catch (IllegalArgumentException expected) { assert expected.message.contains('at least 20 cells') && expected.message.contains('19') && expected.message.contains('Untick') }
Map enough = new LinkedHashMap(data); enough.names = (1..20).collect { 'Cell ' + it }
assert Settings.check(on.values, Protocol.forPage(copy(on.protocol)), true, enough, [:], true).fading_correction == method
assert !Settings.check(off.values, Protocol.forPage(copy(off.protocol)), true, few, [:], true).containsKey('fading_correction') : 'off: a small recording is analysed as before'
println 'PASS: with fewer than 20 cells the correction is refused before the run; without the correction such a recording runs as before'

// the Fiji window has the same option, and its fingerprint holds it only when on
assert plugin.contains("def fadingBox=new javax.swing.JCheckBox(CalciumAnalysisSettings.FADING_LABEL,false)")
assert plugin.contains("if(fadingBox.selected)now[CalciumAnalysisSettings.FADING]=CalciumAnalysisSettings.FADING_METHOD")
assert plugin.contains("if(fadingBox.selected)values[CalciumAnalysisSettings.FADING]=CalciumAnalysisSettings.FADING_METHOD")
println 'PASS: the Step 4 window in Fiji carries the option, off by default'
