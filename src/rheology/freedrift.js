// Free drift: no internal stress. Each piece of ice moves under wind, water drag
// and Coriolis only, as if its neighbours were not there.

export default {
  id: 'freedrift',
  name: 'Free drift',
  description: 'No internal stress: ice moves under wind, water drag and Coriolis only.',
  params: {},
  pileGuard: true,     // nothing resists compression: the model limits pile-up
  noStress: true,
  createState() { return {}; },
  stress(ctx) {
    ctx.sxx.fill(0); ctx.syy.fill(0); ctx.sxy.fill(0);
  },
};
