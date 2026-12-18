// Ionomycin spots: a second recording of the same field marks a spot on each cell that rose there. The field check (same field, shift up to
// 10 px taken off, a different field or a larger shift refused), the frames of the rise, the rule scaled to the noise (a dim
// copy gives the same spots), the dip rule that joins two spots of one cell, the refusals (the recording itself or a copy of it,
// no rise with or without fading, movement, a slow drift), the counts inside outlines, the join proposals, the table of spots
// and the registry's last column. Synthetic recordings; no window.
import ij.ImagePlus
import ij.ImageStack
import ij.gui.OvalRoi
import ij.gui.Roi
import ij.process.ShortProcessor

def loader = new GroovyClassLoader(getClass().classLoader); loader.parseClass(new File('scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'))
def Spots = loader.loadClass('CalciumSpots'), Measurement = loader.loadClass('CalciumMeasurement'), Steps = loader.loadClass('CalciumSteps')
int w = 400, h = 320
// Cells: [x, y, radius, brightness at rest, rise in the second recording]. Cell 0 is long, with two bright ends and no dip
// between them; cells 1 and 2 are two round cells side by side with a dark gap; cell 3 does not respond; the rest respond.
def rnd = new Random(11)
def cells = []
for (int gy = 0; gy < 4; gy++) for (int gx = 0; gx < 6; gx++) cells << [60 + gx * 56 + rnd.nextInt(9) - 4, 60 + gy * 64 + rnd.nextInt(9) - 4, 9, 40, 60]
cells[3][4] = 0                      // does not respond
def longCell = [[150, 290], [172, 290]]   // two bright ends of one long cell, joined by a bright body
def pair = [[268, 288], [296, 288]]       // two separate round cells, a dark gap between them
def risingOnly = null                     // when set, only these cells rise (the long cell and the pair do not)
double fading = 0.05d                     // how much the whole field fades per frame
def field = { int dx, int dy, int f, boolean rising, double scale, double noiseSd, long seed, boolean other ->
    float[] px = new float[w * h]; def noise = new Random(seed * 1000 + f)
    for (int i = 0; i < px.length; i++) px[i] = (float) (scale * (300 - fading * f) + noiseSd * noise.nextGaussian())
    def blob = { double cx, double cy, double sd, double amp -> int r = (int) (3 * sd)
        for (int y = -r; y <= r; y++) for (int x = -r; x <= r; x++) { int xx = (int) Math.round(cx + x + dx), yy = (int) Math.round(cy + y + dy)
            if (xx >= 0 && xx < w && yy >= 0 && yy < h) px[yy * w + xx] += (float) (scale * amp * Math.exp(-(x * x + y * y) / (2 * sd * sd))) } }
    def up = { double rise -> rising && f >= 30 ? rise : 0d }
    if (other) { def r2 = new Random(99); 30.times { blob(30 + r2.nextInt(w - 60), 30 + r2.nextInt(h - 60), 6, 40 + up(60)) } }
    else {
        cells.eachWithIndex { c, i -> blob(c[0], c[1], 6, c[3] + (risingOnly == null || i in risingOnly ? up(c[4]) : 0d)) }
        // the long cell: two round ends and a bar between them, so that the score dips by about 15 % between its two spots
        longCell.each { e -> blob(e[0], e[1], 5, 30 + (risingOnly == null ? up(60) : 0d)) }
        for (int y = 286; y <= 294; y++) for (int x = 150 + dx; x <= 172 + dx; x++) { int yy = y + dy; if (yy >= 0 && yy < h && x >= 0 && x < w) px[yy * w + x] += (float) (scale * (20 + (risingOnly == null ? up(40) : 0d))) }
        pair.each { p -> blob(p[0], p[1], 5, 40 + (risingOnly == null ? up(60) : 0d)) }
    }
    short[] out = new short[w * h]; for (int i = 0; i < out.length; i++) out[i] = (short) Math.max(0, Math.min(65535, Math.round(px[i])))
    new ShortProcessor(w, h, out, null) }
def recording = { int frames, Closure shiftAt, boolean rising, double scale = 1d, double noiseSd = 4d, long seed = 1L, boolean other = false ->
    def st = new ImageStack(w, h); (1..frames).each { f -> def s = shiftAt(f); st.addSlice('' + f, field(s[0], s[1], f, rising, scale, noiseSd, seed, other)) }
    new ImagePlus('recording', st) }
def here = recording(30, { f -> [0, 0] }, false, 1d, 4d, 2L).getStack()
def still = { f -> [3, -2] }   // the second recording sits 3 px right and 2 px up
def iono = recording(60, still, true)
def s = Spots.find(here, iono, '/data/dish 1/ionomycin.tif')
assert s.refused == null : s.refused
assert s.dx == 3 && s.dy == -2 && s.where() == '3 px right and 2 px up' : [s.dx, s.dy]
assert s.match > 0.8 : s.match
assert s.finder && s.onset >= 29 && s.onset <= 31 && s.first > 30 && s.last <= 60 : [s.finder, s.onset, s.first, s.last]
assert s.noise > 0 && s.threshold == 10d * s.noise
// one spot on every responding cell (moved back into this recording's pixels), none on the cell that does not respond
def near = { double x, double y, double r = 3d -> (0..<s.count).findAll { Math.hypot(s.x[it] - x, s.y[it] - y) <= r } }
cells.eachWithIndex { c, i -> def at = near(c[0], c[1]); assert (c[4] > 0 ? at.size() == 1 : at.isEmpty()) : 'cell ' + i + ' ' + c + ': ' + at.collect { [s.x[it], s.y[it]] } }
// the long cell: a spot at each end, joined (no dip between them); the pair: one spot each, not joined (a dark gap)
def ends = longCell.collect { e -> near(e[0], e[1], 6d) }; assert ends.every { it.size() == 1 } : ends
assert s.group[ends[0][0]] == s.group[ends[1][0]] : 'the two ends of the long cell are one cell'
def two = pair.collect { p -> near(p[0], p[1], 4d) }; assert two.every { it.size() == 1 } : two
assert s.group[two[0][0]] != s.group[two[1][0]] : 'two cells with a dark gap between them stay two'
int expected = (cells.count { it[4] > 0 } as int) + 2 + 2
assert s.count == expected && s.groups == expected - 1 : [s.count, s.groups]
println 'PASS: same field found 3 px right and 2 px up and taken off; one spot per responding cell, none on the one that does not respond; the dip rule joins the two ends of a long cell and keeps two cells with a gap apart'

// dim and bright: a copy five times dimmer with half the noise gives the same spots (the rule follows the noise)
def dim = Spots.find(here, recording(60, still, true, 0.2d, 2d), 'dim.tif')
assert dim.refused == null && dim.count == s.count && (0..<s.count).every { k -> (0..<dim.count).any { Math.hypot(dim.x[it] - s.x[k], dim.y[it] - s.y[k]) <= 2 } } : [dim.refused, dim.count, s.count]
assert dim.threshold < 0.6d * s.threshold : [dim.threshold, s.threshold]   // half the camera noise (plus the rounding to whole gray levels)
println 'PASS: a recording five times dimmer gives the same spots: the threshold is ' + String.format(Locale.US, '%.2f', dim.threshold) + ' gray levels there and ' + String.format(Locale.US, '%.2f', s.threshold) + ' here'

// refusals: another field, a shift over 10 px, no rise, movement during frames 1-10, another size, too few frames
def otherField = Spots.find(here, recording(60, still, true, 1d, 4d, 1L, true), 'other.tif')
assert otherField.refused != null && otherField.refused.contains('do not show the same field') && otherField.count == 0 : otherField.refused
def far = Spots.find(here, recording(60, { f -> [15, 0] }, true), 'far.tif')
assert far.refused != null && far.refused.contains('15 px right') && far.refused.contains('more than the 10 px') : far.refused
def flat = Spots.find(here, recording(60, still, false), 'flat.tif')
assert flat.refused != null && flat.refused.startsWith('it does not rise') && !flat.finder : flat.refused
// nothing rises and nothing fades: camera noise alone keeps the brightest squares a little above frames 1-10, and no spot passes
fading = 0d
def still2 = Spots.find(here, recording(60, still, false, 1d, 4d, 5L), 'still.tif')
fading = 0.05d
assert still2.refused != null && still2.refused.startsWith('it does not rise: in frames ') && still2.refused.contains('no place rose by more than 10 times the noise') && still2.count == 0 : [still2.refused, still2.topRise]
// a slow drift: no frame 8 px from where the field sits, but frames 1-10 and the rise frames about 4 px apart
def drifting = Spots.find(here, recording(60, { f -> [(int) Math.round(-4 + 8 * (f - 1) / 59d), 0] }, true), 'drift.tif')
assert drifting.refused != null && drifting.refused.startsWith('its field drifted: during frames ') && drifting.refused.contains('(2.5 px or more)') : drifting.refused
// the recording the cells are chosen on, or a copy of it: its spots would be its own responders
ImagePlus itself = new ImagePlus('drug.tif', here)
assert Spots.find(here, itself, 'drug.tif').refused == Spots.ITSELF
def brighter = new ImageStack(w, h); (1..here.getSize()).each { brighter.addSlice('' + it, here.getProcessor(it).duplicate().convertToFloat().tap { add(1d) }) }
def copied = Spots.find(here, new ImagePlus('drug copy.tif', brighter), 'drug copy.tif')
assert copied.refused == Spots.ITSELF && copied.match >= 0.99d : [copied.refused, copied.match]
assert Spots.ITSELF.startsWith('it is this recording itself, so its spots would show the response to the test drug')
def shaken = Spots.find(here, recording(60, { f -> f <= 3 ? [16, 3] : [3, -2] }, true), 'shaken.tif')
assert shaken.refused != null && shaken.refused.contains('the field moved in it during frames 1-3') : shaken.refused
def small = Spots.find(here, new ImagePlus('small', new ShortProcessor(200, 100)), 'small.tif')
assert small.refused.contains('200 x 100 pixels and this recording 400 x 320')
def stackOf = { int frames -> def st = new ImageStack(w, h); frames.times { st.addSlice('' + it, new ShortProcessor(w, h)) }; new ImagePlus('few', st) }
assert Spots.find(here, stackOf(12), 'few.tif').refused.contains('it has 12 frames')
def twoChannels = stackOf(40); twoChannels.setDimensions(2, 1, 20)
assert Spots.find(here, twoChannels, 'two.tif').refused == 'it has 2 channels; the plugin reads recordings of one channel'
println 'PASS: refused with a reason: another field (' + String.format(Locale.US, '%.2f', otherField.match) + '), a field 15 px away, no rise (fading or not), movement in frames 1-3, a drift of ' + String.format(Locale.US, '%.1f', drifting.drift) + ' px, the recording itself and a copy of it, another size, 12 frames, two channels'

// the frames where the field rises most, when its own response finder finds no response: only two cells respond, too few
// squares change for the response finder
risingOnly = [0, 7]
def few = Spots.find(here, recording(60, still, true), '/data/dish 1/few.tif')
risingOnly = null
assert few.refused == null && !few.finder && few.why && few.first >= 30 && few.last == few.first + 19 && few.topRise > 1 : [few.refused, few.finder, few.why, few.first, few.last, few.topRise]
assert few.count == 2 && [0, 7].every { i -> (0..<few.count).any { Math.hypot(few.x[it] - cells[i][0], few.y[it] - cells[i][1]) <= 3 } } : (0..<few.count).collect { [few.x[it], few.y[it]] }
assert few.sentence().contains('its response finder found no response (' + few.why + '), so the rise picture is frames ' + few.first + '-' + few.last + ', where the brightest 1 % of its 24-pixel squares rise most')
println 'PASS: when only two cells respond the response finder finds none (' + few.why + '); the frames where the brightest 1 % of the squares rise most are used (' + few.first + '-' + few.last + ', by ' + String.format(Locale.US, '%.1f', few.topRise) + ' gray levels) and the two cells get a spot'

// counts inside outlines, spots in no outline, and the proposals to join two outlines
def oval = { double x, double y, int r = 16 -> new OvalRoi((int) (x - r), (int) (y - r), 2 * r, 2 * r) }
def outlines = cells.findAll { it[4] > 0 }.drop(1).collect { c -> oval(c[0], c[1]) }   // the first responding cell has no outline
def responding = cells.findAll { it[4] > 0 }
assert outlines.every { s.countIn(it) == 1 }
Roi both = new OvalRoi(140, 274, 50, 32); assert s.countIn(both) == 1 : 'the long cell is one cell'
Roi pairOutline = new OvalRoi(254, 272, 58, 32); assert s.countIn(pairOutline) == 2 : 'two cells in one outline'
Roi empty = oval(cells[3][0], cells[3][1]); assert s.countIn(empty) == 0
def free = s.outside(outlines + [both, pairOutline, empty], 0)
assert free.size() == 1 && Math.hypot(s.centre(free[0])[0] - responding[0][0], s.centre(free[0])[1] - responding[0][1]) <= 3 : free
assert s.outside(outlines + [both, pairOutline, empty], 400).isEmpty() : 'spots near the edge are not listed while the edge is left out'
// a spot in no outline on offer, but inside a suggestion left out at the edge: heldBy names it, in the order given, and no other
Roi leftOut = oval(responding[0][0], responding[0][1], 20)
assert s.heldBy(free, [leftOut]) == free && s.heldBy(free, [empty]).isEmpty() && s.heldBy([], [leftOut]).isEmpty()
List all = (0..<s.groups).collect { it }
assert s.heldBy(all, outlines + [leftOut]) == all.findAll { g -> (outlines + [leftOut]).any { s.groupsIn(it).contains(g) } } && s.heldBy(all.reverse(), [both, pairOutline]) == all.reverse().findAll { g -> s.groupsIn(both).contains(g) || s.groupsIn(pairOutline).contains(g) }
int[] t = s.tally(40); assert t[0] == s.count && t[2] == s.groups && t[1] <= t[0] && t[3] <= t[2]
// an outline without a spot touching exactly one outline with a spot: one proposal; touching two: none
Roi a = new OvalRoi(100, 100, 30, 30), b = new OvalRoi(131, 100, 30, 30), c = new OvalRoi(69, 100, 30, 30), d = new OvalRoi(200, 200, 30, 30)
assert Spots.joinProposals([a, b, d] as Roi[], [0, 1, 1] as int[], w, h) == [[empty: 0, full: 1]]
assert Spots.joinProposals([a, b, c] as Roi[], [0, 1, 1] as int[], w, h).isEmpty() : 'touches two neighbours with a spot'
assert Spots.joinProposals([a, b, c] as Roi[], [0, 1, 0] as int[], w, h) == [[empty: 0, full: 1]] : 'the outline on the left touches only an outline without a spot'
assert Spots.joinProposals([a, d] as Roi[], [0, 1] as int[], w, h).isEmpty() : 'far apart'
println 'PASS: spots counted inside outlines (one, two, none), the spot in no outline found (and named when a suggestion left out at the edge holds it), and a join proposed only for an outline without a spot that touches exactly one with a spot'

// the table and the record
def rows = s.rows()
assert rows[0] == ['Spot', 'x', 'y', 'score', 'joined_with'] && rows.size() == s.count + 1
int e0 = ends[0][0], e1 = ends[1][0]
assert rows[e0 + 1][4] == String.valueOf(e1 + 1) && rows[e1 + 1][4] == String.valueOf(e0 + 1) && rows[two[0][0] + 1][4] == ''
assert rows.drop(1).every { it[1] ==~ /\d+/ && it[2] ==~ /\d+/ && it[3] ==~ /\d+\.\d\d/ }
String said = s.sentence()
assert said.startsWith('Ionomycin spots: ' + s.count + ' spots from ionomycin.tif (60 frames)') && said.contains(s.groups + ' after joining two spots that belong to one cell by the dip rule') && said.contains('sits 3 px right and 2 px up of this one, and the spots were moved back by that much') && !said.contains('\u2014') : said
// the limits say what was measured: whether a cell rose there can go with its response to the test drug
assert said.contains('whether a cell rose there can go with its response to the test drug') && said.contains('8 of the 15 capsaicin responders held a spot and 20 of the 199 other cells') && !said.contains('say nothing') : said
assert said.contains('During those frames its field sits ') && said.contains('px from where it sat in frames 1-10')
assert otherField.sentence().startsWith('Ionomycin spots: none from other.tif: its first 10 frames do not show the same field')
println 'PASS: the table (Spot, x, y, score, joined_with) and the record of what was done'

// the registry: the last column only when there are spots; without them the table is as before
def steps = Steps.newInstance(); steps.w = w; steps.h = h
Roi[] measured = outlines.take(3) as Roi[]
List plain = Measurement.registry(measured, measured, [10, 10, 10] as int[], steps, 'All-frames structural review')
List withSpots = Measurement.registry(measured, measured, [10, 10, 10] as int[], steps, 'All-frames structural review', null, null, measured.collectEntries { [Measurement.idFor(it), s.countIn(it)] })
assert plain[0] == ['Cell','ROI_ID','Accepted','Included_in_measurement','Exclusion_reason','ROI_sha256','Area_pixels','Background_pixels','Near_edge','Selection_basis']
assert withSpots[0] == plain[0] + ['Ionomycin_spots'] && withSpots.drop(1).every { it[-1] == 1 } && withSpots.drop(1).collect { it.dropRight(1) } == plain.drop(1)
println 'PASS: the registry gets Ionomycin_spots as its last column only when there are spots'
System.exit(0)   // ImageJ's blur threads would keep the test open for a minute
