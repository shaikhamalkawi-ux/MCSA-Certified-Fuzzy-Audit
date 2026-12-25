const el = id => document.getElementById(id);
const format = n => Number.isFinite(n) ? n.toPrecision(6) : '—';
const integer = n => Number.isFinite(n) ? n.toLocaleString('en-US') : '—';
function rows(id, data) {
  const body = el(id); body.replaceChildren();
  for (const line of data) {
    const tr = document.createElement('tr');
    for (const v of line) { const td = document.createElement('td'); td.textContent = v; tr.append(td); }
    body.append(tr);
  }
}
async function loadExtension() {
  try {
    const response = await fetch('c07_extension.json');
    if (!response.ok) throw new Error('Aggregate results unavailable');
    const study = await response.json();
    const all = study.primary_exchange.sort((a,b) => a.fold.localeCompare(b.fold));
    const select = el('computeFold');
    for (const r of all) {
      const option = document.createElement('option');
      option.value = r.fold; option.textContent = r.fold + ' · ' + integer(r.n) + ' rows';
      select.append(option);
    }
    select.value = 'S0';
    function render() {
      const r = all.find(d => d.fold === select.value);
      if (!r) return;
      el('computeSummary').textContent = r.status + ' · τ = ' + format(r.tau) +
        ' · margin [' + format(r.margin_lower) + ', ' + format(r.margin_upper) + ']' +
        ' · final restricted rows ' + integer(r.final_rows) + ' of ' + integer(r.n) +
        ' · replayed proof row bundles ' + integer(r.proof_rows) + '.';
      rows('computeTrace', r.trace.map(t => [t.iteration, integer(t.rows), format(t.lower), format(t.upper)]));
      el('computeDirect').textContent = r.direct.success ?
        'Direct SLSQP objective: ' + format(r.direct.objective) + '; independently feasible upper: ' +
        format(r.direct.verified_upper) + '. Exchange ' + format(r.seconds) + ' s; direct ' +
        format(r.direct.seconds) + ' s. Timings are illustrative, not a scalable speed guarantee.' :
        'No successful direct dense comparison reported for this record. Exchange interval and gate were checked separately.';
    }
    select.addEventListener('change', render); render();
    rows('featureStats', study.features.map(f => [f.test_chord, format(f.four.tsk), format(f.five.tsk), format(f.four.linear), format(f.five.linear)]));
    rows('robotStats', study.robot.flatMap(r => r.gates.map(g => [r.family, integer(r.rows), g.eps, g.grid, g.full, g.recal, integer(g.mandatory)])));
  } catch (error) { el('computeSummary').textContent = 'Extended audit unavailable: ' + error.message; }
}
loadExtension();
