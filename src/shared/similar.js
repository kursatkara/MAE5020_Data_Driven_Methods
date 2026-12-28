/* Similarity of a wing model and a wing in flight: air as an ideal gas with gamma = 1.4, viscosity by Sutherland's law, the standard atmosphere up to 20 km. */
const SIM = (() => {
  const { sqrt, exp } = Math, G = 1.4, R = 287.05, mu = T => 1.458e-6 * T ** 1.5 / (T + 110.4), a = T => sqrt(G * R * T);
  const air = h => { const T = h < 11000 ? 288.15 - 0.0065 * h : 216.65, p = h < 11000 ? 101325 * (T / 288.15) ** 5.25588 : 22632 * exp(-9.80665 * (h - 11000) / (R * 216.65)); return { T, p }; };
  // the state of a stream: chord c in m, Mach number M, static pressure p in Pa, static temperature T in K
  const state = (c, M, p, T) => { const rho = p / (R * T), U = M * a(T), m = mu(T); return { c, M, p, T, rho, U, mu: m, Re: rho * U * c / m, q: 0.5 * rho * U * U }; };
  const FLIGHT = { 'Airliner in cruise': { c: 7, M: 0.8, h: 11000 }, 'Light airplane': { c: 1.6, M: 0.16, h: 1000 }, 'Small drone': { c: 0.2, M: 0.045, h: 100 } };
  const flight = k => { const q = FLIGHT[k], s = air(q.h); return { ...state(q.c, q.M, s.p, s.T), h: q.h }; };
  return { state, flight, FLIGHT, air, mu, a };
})();
if (typeof module !== 'undefined') module.exports = SIM;
