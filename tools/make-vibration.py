"""Writes src/shared/vibration.js and notebooks/data/bearing-vibration.npz from the raw files of the IMS bearing test (University of Cincinnati, NASA).

    python tools/make-vibration.py FOLDER FILE CHANNEL

FOLDER holds the 984 files of the run of February 2004 (four columns, bearing 1 is the first one). FILE and CHANNEL give the unknown record of homework 10,
from another run of the same machine. Its origin is not written here, because the homework asks for it.
"""
import os, sys
import numpy as np
folder, unknown, channel = sys.argv[1], sys.argv[2], int(sys.argv[3]); root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
n = 20480; fs = 20480.; w = np.hanning(n + 1)[:-1]
files = sorted(f for f in os.listdir(folder) if f.startswith('2004.'))
B = np.array([np.round(1000 * np.loadtxt(os.path.join(folder, f), usecols=0)) for f in files]).astype(np.int16)          # mV
def amp(x): return 2*abs(np.fft.rfft((x-x.mean())*w))/w.sum()
def env(x,lo,hi):
    X=np.fft.fft(x-x.mean()); f=np.fft.fftfreq(n,1/fs); X[(f<lo)|(f>hi)]=0; return abs(np.fft.ifft(2*X))
AL=''.join(chr(c) for c in range(35,127) if chr(c) not in "\\'`<&$"); K=len(AL)
off=K*K//2
def enc(v): v=v+off; assert v.min()>=0 and v.max()<K*K; return ''.join(AL[q//K]+AL[q%K] for q in v)
E=np.array([amp(env(x/1000.,3000,6000)) for x in B])
line=E[:,234:239].max(1)
days=[0,72,144,216,288,360,432,504,532,576,648,720,792,864,936,980]
# envelope spectra 0 to 800 Hz: the largest value of 4 lines
R=[[int(round(1e4*E[i][k:k+4].max())) for k in range(0,800,4)] for i in days]
pick=list(range(0,982,6))
out=f"""/* Vibration of a bearing that fails, in volts. Used by the section on spectra and its playground. Needs nothing.
   Data: IMS, University of Cincinnati, and NASA (run of February 2004, bearing 1): 2000 revolutions per minute, a record of 20 480 readings in one second every ten minutes until the outer race was broken.
   They were read by a copy on GitHub, and the mean size of all 984 records agrees with the table in classics.js.
     VIB.day0, VIB.day5       two whole records, 0 and 4.9 days after the start, 20 480 readings each
     VIB.ridge                for some records: {{ day, a }}, a = spectrum of the envelope (band 3000 to 6000 Hz, Hann window), the largest amplitude in V of each group of 4 lines from 0 to 800 Hz
     VIB.line                 for every sixth record: [day, amplitude at 234 to 238 Hz in the same spectrum]
     VIB.alarm                 first of six records in a row above the largest value of the first 500, counted from 0: for this line divided by the median from 150 to 400 Hz, and for the RMS value
     VIB.parts                calculated frequencies of the parts in Hz; VIB.turn = revolutions per second */
const VIB = (() => {{
  const A = {AL!r}, K = A.length, H = K * K >> 1, read = s => {{ let v = null; return () => v || (v = Float64Array.from({{ length: s.length / 2 }}, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) / 1000)); }};
  const a = read({enc(B[0].astype(int))!r}),
    b = read({enc(B[700].astype(int))!r});
  const ridge = {[[round(i/144,3),r] for i,r in zip(days,R)]}.map(([day, l]) => ({{ day, a: l.map(v => v / 1e4) }}));
  const line = {[int(round(1e4*line[i])) for i in pick]}.map((v, i) => [i / 24, v / 1e4]);
  // 16 rollers of 0.331 in on a circle of 2.815 in, contact angle 15.17 degrees
  const turn = 2000 / 60, g = 0.331 / 2.815 * Math.cos(15.17 * Math.PI / 180), parts = {{ shaft: turn, cage: turn / 2 * (1 - g), roller: turn * 2.815 / 0.331 / 2 * (1 - g * g), pit: turn * 2.815 / 0.331 * (1 - g * g), outer: 8 * turn * (1 - g), inner: 8 * turn * (1 + g) }};
  return {{ fs: 20480, get day0() {{ return a(); }}, get day5() {{ return b(); }}, ridge, line, parts, turn, alarm: {{ line: 532, size: 532 }} }};
}})();
if (typeof module !== 'undefined') module.exports = VIB;
"""
open(os.path.join(root, 'src/shared/vibration.js'), 'w').write(out)
U = np.round(1000 * np.loadtxt(unknown, usecols=channel)).astype(np.int16)
np.savez_compressed(os.path.join(root, 'notebooks/data/bearing-vibration.npz'), first_day=B[0], day_4_9=B[700], unknown=U, fs=np.int32(fs))
