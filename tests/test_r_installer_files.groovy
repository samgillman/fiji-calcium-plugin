// Which micromamba files the R setup accepts. Nothing is downloaded and no file is run.
// On 18 Dec 2026 the micromamba project replaced the Linux and Mac files of release 2.10.0-0 under the same name, and every
// new R setup on those systems failed with "R installer checksum verification failed". Both files are accepted since.
def loader = new GroovyClassLoader(getClass().classLoader)
loader.parseClass(new File('scripts/Plugins/Calcium Imaging/Calcium_Cells_Step_By_Step.groovy'))
def Runtime = loader.loadClass('CalciumRRuntime')
def Installer = loader.loadClass('CalciumInstaller')

// The earlier file (still on every computer set up before 18 Dec 2026) and the file served since, for each platform.
def expected = [
    'linux-64':['701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd','443d1d661dae658b6759b11202ab3f914678e4a0fff571d27c0d574182d1b520'],
    'osx-64':['8421462a1ef1df9f7acd114f9e2a24c1332ce4f4e29f44465b4acb44e2755172','7145a006d7885546b4e3fdfb5115eafa8a8a19b7e11f3d1fdb7ae3ac25bae2dc'],
    'osx-arm64':['c547639f5caf742236641c362746abb4a3505774753ecd08fe341643670c4c01','ac64879196cd2dac613001da3ca6692d50a2ae1610abea22de054de24dae6476'],
    'win-64':['f8b4284bd4eb1134122eaf93b3ea6c7be567e596de5829e1a6f478e34e41974a']]
assert Runtime.MAMBA_VERSION == '2.10.0-0' : 'another micromamba version needs its own checksums, and this list checked again'
assert Runtime.HASHES == expected
def all = Runtime.HASHES.values().flatten()
assert all.every { it ==~ /[0-9a-f]{64}/ } && all.unique(false).size() == all.size()
// every platform the setup supports has a file
[['Mac OS X','aarch64'],['Mac OS X','x86_64'],['Windows 11','amd64'],['Linux','amd64']].each { os, arch -> assert Runtime.HASHES[Runtime.platform(os, arch)] }

// accepted() goes by the bytes of the file and by the platform
byte[] first = 'the file served until 18 Dec 2026'.getBytes('UTF-8'), second = 'the file served since'.getBytes('UTF-8'), other = 'some other file'.getBytes('UTF-8')
def standIn = ['osx-arm64':[Installer.digest(first), Installer.digest(second)], 'win-64':[Installer.digest(other)]]
assert Runtime.accepted('osx-arm64', first, standIn) && Runtime.accepted('osx-arm64', second, standIn)
assert !Runtime.accepted('osx-arm64', other, standIn) : 'a file listed for another platform only is refused'
assert Runtime.accepted('win-64', other, standIn) && !Runtime.accepted('win-64', first, standIn)
assert !Runtime.accepted('linux-64', first, standIn) : 'a platform without a list accepts nothing'
assert !Runtime.accepted('osx-arm64', null, standIn) && !Runtime.accepted('osx-arm64', new byte[0], standIn)
// with the real list: a file that is not micromamba is refused on every platform
expected.keySet().each { assert !Runtime.accepted(it, other) }

// the launcher on disk is checked against the same list: missing or altered, it is refused in words
File home = File.createTempDir('calcium-r-files-', '')
try {
    def runtime = Runtime.newInstance(home: home)
    def refused = { try { runtime.verifyExecutable(); null } catch (IOException e) { e.message } }
    assert refused() == 'The R launcher failed verification. Run setup again.'
    runtime.executable().parentFile.mkdirs(); runtime.executable().bytes = other
    assert refused() == 'The R launcher failed verification. Run setup again.'
} finally { home.deleteDir() }
println 'PASS: R installer files: the earlier and the present micromamba 2.10.0-0 file accepted on Linux and Mac, one on Windows, anything else refused'
