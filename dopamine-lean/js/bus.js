/* bus.js — one shared snapshot of the running kinetic model.
 * app.js writes it every frame; oxui.js reads it. Nothing else touches it, and
 * nothing flows the other way, so the oxidant layer cannot perturb the model
 * the rest of the page is simulating.
 */
export const BUS = { state: null, diag: null, knobs: null, t: 0, rev: 0 };

export function publish(state, diag, knobs, t) {
  BUS.state = state; BUS.diag = diag; BUS.knobs = knobs; BUS.t = t; BUS.rev++;
}
