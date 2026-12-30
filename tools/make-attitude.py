"""Writes src/shared/attitude.js and notebooks/data/attitude.npz from two trials of the BROAD data set (D. Laidig et al., 2021, CC BY 4.0).

    python tools/make-attitude.py FOLDER

FOLDER is data_mat of https://github.com/dlaidig/broad. The trials are 12 (carried by hand) and 25 (the same sensor, and somebody taps on it).
All readings are means of ten, so the time step is 0.035 s. `rate` is the rate of the roll angle: the gyro about the long axis and the small part that comes from pitch and yaw.
For this part the direction of the vertical is needed. It is estimated from the sensors alone (a filter with a fixed gain and the offsets of the first 20 s at rest), never from the cameras.
"""
import glob, os, sys
import numpy as np, scipy.io as sio
folder = sys.argv[1]; root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); FS, M, DT = 2000 / 7, 10, 0.035

def trial(number, t0, t1):
    m = sio.loadmat(glob.glob(os.path.join(folder, '%02d_*.mat' % number))[0]); g, a, q = m['imu_gyr'], m['imu_acc'], m['opt_quat']; assert abs(m['sampling_rate'].item() - FS) < 1e-6
    b = g[:int(20 * FS)].mean(0); u = a[:200].mean(0); u /= np.linalg.norm(u); U = np.empty_like(a)
    for i in range(len(g)):                                      # the vertical, seen from the sensor
        u = u - np.cross(g[i] - b, u) / FS; u /= np.linalg.norm(u); u = u + 0.02 / FS * (a[i] / 9.81 - u); u /= np.linalg.norm(u); U[i] = u
    phi, theta = np.arctan2(U[:, 1], U[:, 2]), np.arcsin(-U[:, 0])
    rate = np.degrees(g[:, 0] + np.tan(theta) * (g[:, 1] * np.sin(phi) + g[:, 2] * np.cos(phi)))
    w, x, y, z = q.T; true = np.degrees([np.arctan2(2 * (y * z + w * x), 1 - 2 * (x * x + y * y)), np.arcsin(-2 * (x * z - w * y))]).T
    k0, k1 = round(t0 / DT), round(t1 / DT); mean = lambda v: v[k0 * M:k1 * M].reshape(k1 - k0, M, -1).mean(1).squeeze(); A = mean(a); end = np.arange(k0 + 1, k1 + 1) * M - 1
    out = dict(rate=mean(rate), acc=np.degrees(np.arctan2(A[:, 1], A[:, 2])), true=true[end], gyro=np.degrees(mean(g)), force=A, first=np.array([true[k0 * M - 1, 0]])); assert all(np.isfinite(v).all() for v in out.values())
    return out

runs = {'hand': trial(12, 28, 168), 'taps': trial(25, 28, 168)}
for n, r in runs.items(): print(n, {k: (round(float(v.min()), 2), round(float(v.max()), 2)) for k, v in r.items()})
AL = ''.join(chr(c) for c in range(35, 127) if chr(c) not in "\\'`<&$"); K = len(AL); H = K * K // 2
def enc(v, s): v = np.round(np.asarray(v) / s).astype(int) + H; assert v.min() >= 0 and v.max() < K * K, (v.min(), v.max()); return ''.join(AL[q // K] + AL[q % K] for q in v)
STEP = {'hand': (0.05, 0.01, 0.01), 'taps': (0.05, 0.05, 0.01)}
def js(name): r, s = runs[name], STEP[name]; return "{ rate: read(%r, %g), acc: read(%r, %g), true: read(%r, %g) }" % (enc(r['rate'], s[0]), s[0], enc(r['acc'], s[1]), s[1], enc(r['true'][:, 0], s[2]), s[2])
open(os.path.join(root, 'src/shared/attitude.js'), 'w').write(f"""/* The roll angle of a small motion sensor that is moved by hand, measured in three ways. Used by the section on the Kalman filter and its playground. Needs nothing.
   Data: D. Laidig, M. Caruso, A. Cereatti and T. Seel, BROAD, 2021 (doi:10.3390/data6070072), CC BY 4.0, trials 12 and 25, seconds 28 to 168. Changed: means of ten readings, rounded, and one angle of three. Written by tools/make-attitude.py.
     ATT.dt                    time step in s
     ATT.hand, ATT.taps        two runs, the second one with taps on the sensor:
       .rate()                 rate of the roll angle in degrees per second, from the gyros, mean over each step
       .acc()                  roll angle in degrees from the direction of gravity in the accelerometer, mean over each step
       .true()                 roll angle in degrees at the end of each step, from eight cameras */
const ATT = (() => {{
  const A = {AL!r}, K = A.length, H = K * K >> 1, read = (s, d) => {{ let v = null; return () => v || (v = Float64Array.from({{ length: s.length / 2 }}, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) * d)); }};
  const hand = {js('hand')};
  const taps = {js('taps')};
  return {{ dt: {DT}, hand, taps }};
}})();
if (typeof module !== 'undefined') module.exports = ATT;
""")
np.savez_compressed(os.path.join(root, 'notebooks/data/attitude.npz'), dt=DT, **{f'{n}_{k}': np.round(v, 4).astype(np.float32) for n, r in runs.items() for k, v in r.items()})
