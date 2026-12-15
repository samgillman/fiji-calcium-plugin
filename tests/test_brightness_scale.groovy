// The brightness scale (2026.12.14.1): one number per recording, taken from the 90th percentile of the all-frames picture, by which
// every gray-level setting of the pictures, the grades and the "never background" rule is multiplied. A recording as dim as those
// the settings were chosen on (18 Nov 2026) has scale 1 and is handled exactly as before.
import ij.ImagePlus
import ij.ImageStack
import ij.gui.Roi
import ij.process.ShortProcessor

def loader = new GroovyClassLoader(getClass().classLoader); loader.parseClass(new File('scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'))
def Steps = loader.loadClass('CalciumSteps')
assert System.getProperty('calcium.steps.brightness_scale') == null : 'this test needs the automatic scale'

// ---- the rule ----
assert Steps.SCALE_PERCENTILE == 0.90d && Steps.SCALE_REFERENCE == 4.4d && Steps.SCALE_UP_TO == 8.5d
// the 13 recordings of 18 Nov 2026 (90th percentile of the all-frames picture, measured 14 Dec 2026): all scale 1
[3.07, 4.24, 3.25, 4.75, 2.82, 2.28, 8.28, 5.60, 6.95, 4.11, 2.65, 4.71, 5.03].each { assert Steps.scaleFor(it as double) == 1d : it }
assert Steps.scaleFor(0d) == 1d && Steps.scaleFor(8.5d) == 1d && Steps.scaleFor(Double.NaN) == 1d
assert Steps.scaleFor(8.51d) == 1.9d && Steps.scaleFor(8.74d) == 2.0d : 'just above: the dimmest recording of 14 Dec 2026'
// the capsaicin recordings of 14 Dec 2026
assert Steps.scaleFor(39.17d) == 8.9d && Steps.scaleFor(42.09d) == 9.6d && Steps.scaleFor(25.86d) == 5.9d && Steps.scaleFor(10.88d) == 2.5d
assert Steps.levels(2d) == '2' && Steps.levels(2d * 8.9d) == '17.8' && Steps.levels(8d * 8.9d) == '71.2' && Steps.levels(4d * 8.9d) == '35.6'

// ---- grades: a picture k times brighter, graded with scale k, gets the grades of the dim picture ----
int w = 240, h = 240
def gradeOf = { double k, int x, int y, int side, double base, double brightShare, double bright, double around = 0d ->
    float[] pic = new float[w * h]; java.util.Arrays.fill(pic, (float) (around * k))
    int total = side * side, lit = (int) Math.round(brightShare * total), n = 0
    for (int yy = y; yy < y + side; yy++) for (int xx = x; xx < x + side; xx++) pic[yy * w + xx] = (float) ((n++ < lit ? bright : base) * k)
    def s = Steps.newInstance(); s.w = w; s.h = h; s.blind = true; s.blindPic = pic; s.flat = pic; s.scale = k
    (int) s.grade(new Roi(x, y, side, side))[0]
}
def cases = [[100, 100, 30, 3d, 0d, 0d, 0d]: 1, [100, 100, 30, 0.1d, 0d, 0d, 0d]: 2, [100, 100, 30, 3d, 0.05d, 20d, 0d]: 1, [100, 100, 20, 3d, 0.05d, 20d, 0d]: 2,
             [100, 100, 30, 3d, 0.05d, 9d, 3.1d]: 2, [100, 100, 30, 3d, 0.30d, 12d, 0d]: 1, [100, 100, 30, 3d, 0.65d, 9.5d, 0d]: 3, [100, 100, 30, 9d, 0.30d, 14d, 0d]: 3,
             [100, 100, 30, 14d, 0d, 0d, 0d]: 3, [0, 100, 30, 3d, 0.05d, 20d, 0d]: 2, [100, 100, 10, 3d, 0d, 0d, 0d]: 4]
cases.each { c, want -> [1d, 2.5d, 8.9d].each { k -> assert gradeOf(k, c[0], c[1], c[2], c[3], c[4], c[5], c[6]) == want : "scale $k, case $c" } }
// without the scale the bright recording is what 2026.11.25.1 made of it: an even cell of 26.7 gray levels is "very bright"
assert gradeOf(1d, 100, 100, 30, 3d * 8.9d, 0d, 0d) == 3

// ---- one picture: the scale, the log and the pictures for Cellpose ----
def picture = { double cell -> float[] pic = new float[w * h]; for (int i = 0; i < pic.length; i++) if (i % 10 < 3) pic[i] = (float) cell; pic }   // 30 % of the field is cell
def dim = Steps.newInstance(); dim.w = w; dim.h = h; dim.scaleFromPicture(picture(4d))
assert dim.scale == 1d && dim.brightness == 4d
assert dim.log.any { it.startsWith('Brightness scale: 1.') && it.contains('is 4.0 gray levels') && it.contains('every gray-level setting is used as written') } : dim.log
def brightRec = Steps.newInstance(); brightRec.w = w; brightRec.h = h; brightRec.scaleFromPicture(picture(40d))
assert brightRec.scale == 9.1d && brightRec.brightness == 40d : 'ten times the light, ten times the percentile'
assert brightRec.log.any { it.startsWith('Brightness scale: 9.1.') && it.contains('is 40.0 gray levels') && it.contains('multiplied by it') && it.contains('Measurements are not scaled') } : brightRec.log
// the default picture for Cellpose is capped at BLIND_CAP x scale
brightRec.startBlind(1, 10, picture(40d))
assert java.util.Arrays.equals(brightRec.blindDetectionPicture(), brightRec.blindDetectionPicture(2d * 9.1d))
assert brightRec.blindRecipe().contains('from 0 to 18.2 and from 0 to 72.8 gray levels')
dim.startBlind(1, 10, picture(4d))
assert java.util.Arrays.equals(dim.blindDetectionPicture(), dim.blindDetectionPicture(2d)) && dim.blindRecipe().contains('from 0 to 2 and from 0 to 8 gray levels')
// set by hand
System.setProperty('calcium.steps.brightness_scale', '1')
try {
    def forced = Steps.newInstance(); forced.scaleFromPicture(picture(40d))
    assert forced.scale == 1d && forced.log.any { it.contains('the scale was set by hand') }
} finally { System.clearProperty('calcium.steps.brightness_scale') }

// ---- a whole recording (needs Fiji's commands, so only with a screen: python tools/run_tests.py --gui) ----
if (!java.awt.GraphicsEnvironment.isHeadless()) {
    def movie = { double cell ->
        int mw = 300, mh = 300; def st = new ImageStack(mw, mh)
        for (int f = 0; f < 24; f++) {
            short[] px = new short[mw * mh]; java.util.Arrays.fill(px, (short) 100)
            for (int cy = 20; cy < 280; cy += 40) for (int cx = 20; cx < 280; cx += 40) for (int y = cy; y < cy + 22; y++) for (int x = cx; x < cx + 22; x++) px[y * mw + x] = (short) Math.round(100 + cell)
            st.addSlice(new ShortProcessor(mw, mh, px, null))
        }
        new ImagePlus('synthetic', st)
    }
    def low = Steps.newInstance(); low.prepare(movie(4d), false)
    assert low.scale == 1d && low.brightness > 2d && low.brightness <= 8.5d : low.brightness
    assert low.log.any { it.contains('shown 0-8.0') } && low.allPic.getDisplayRangeMax() == 8d
    assert !low.bright.any { it } : 'cells of 4 gray levels are not very bright'
    def high = Steps.newInstance(); high.prepare(movie(40d), false)
    assert high.scale > 4d && Math.abs(high.scale - 10d * low.brightness / 4.4d) < 0.3d : high.scale + ' against ' + low.brightness
    assert Math.abs(high.allPic.getDisplayRangeMax() - 8d * high.scale) < 1e-3
    assert !high.bright.any { it } : 'with the scale, cells of 40 gray levels are cells, not very bright objects'
    System.setProperty('calcium.steps.brightness_scale', '1')
    try { def forced = Steps.newInstance(); forced.prepare(movie(40d), false); assert forced.scale == 1d && forced.bright.any { it } : 'without the scale they are very bright' }
    finally { System.clearProperty('calcium.steps.brightness_scale') }
    println 'PASS: brightness scale on a whole recording: display range and very-bright mask'
}
println 'PASS: brightness scale: 1 for the recordings of 18 Nov 2026, the same grades for a brighter picture with its scale, the scale of a picture in its log and Cellpose pictures, and set by hand'
System.exit(0)   // with a screen, Fiji's own threads would keep the test open
