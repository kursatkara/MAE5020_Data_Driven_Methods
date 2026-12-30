/* The home page: the week of today, and the small moving pictures (thumbs.js). */
(() => {
  const $ = id => document.getElementById(id), rows = [...document.querySelectorAll('.weeks tr[data-from]')], calm = matchMedia('(prefers-reduced-motion:reduce)');
  let moving = !calm.matches; try { const m = localStorage.getItem('mae5020-motion'); if (m) moving = m === 'on'; } catch (e) { /* none */ }

  /* ---------- the week of today. A week begins on Monday, and its row holds until the next one begins ---------- */
  // from Friday, 5 PM, when the homework is in, the card shows the next week
  const day = x => [x.getFullYear(), x.getMonth() + 1, x.getDate()].map(q => String(q).padStart(2, '0')).join('-'), at = new Date(), wd = (at.getDay() + 6) % 7, over = wd > 4 || (wd === 4 && at.getHours() >= 17);
  const d = new Date(), today = [d.getFullYear(), d.getMonth() + 1, d.getDate()].map(x => String(x).padStart(2, '0')).join('-'), last = document.querySelector('.weeks').dataset.last;
  if (over) d.setDate(d.getDate() + 7 - wd); const till = day(d) <= last ? day(d) : today, row = today <= last && rows.filter(r => r.dataset.from <= till).pop(), next = row && till !== today && row.dataset.from > today;
  if (row) {
    row.classList.add('here'); row.setAttribute('aria-current', 'date'); const n = row.dataset.week;
    $('nowWhen').textContent = `${next ? 'Next week' : 'This week'}${n === '0' ? '' : ` · Week ${n}`}`; $('nowName').textContent = row.querySelector('.wt b').textContent; $('nowText').textContent = (row.querySelector('.wt .ab') || { textContent: 'No class.' }).textContent;
    $('nowMore').replaceChildren(...[...row.querySelectorAll('.wt .meet, .wt .task:not([data-long]), .wt .due')].map(e => e.cloneNode(true))); $('nowMore').querySelectorAll('[data-day]').forEach(e => { if (e.dataset.day === today) e.classList.add('today'); });
    $('nowActs').replaceChildren(...[...row.querySelectorAll('.on a.sec')].map(a => { const b = a.cloneNode(true); b.className = 'btn go'; return b; }), Object.assign(document.createElement('a'), { className: 'btn', href: '#' + row.id, textContent: 'See the schedule' }));
  }

  else if (today > last) { $('nowWhen').textContent = 'After the term'; $('nowName').textContent = 'The course has ended'; $('nowText').textContent = 'All sections, playgrounds and notebooks stay open. The schedule below is that of the past term.'; $('nowMore').replaceChildren(); $('nowActs').replaceChildren(Object.assign(document.createElement('a'), { className: 'btn', href: '#learn', textContent: 'See the topics' })); }

  /* ---------- one button stops everything that moves on the page ---------- */
  const move = on => { moving = on; THUMBS.move(on); document.querySelectorAll('[data-move]').forEach(b => { b.setAttribute('aria-pressed', !on); b.querySelector('span').textContent = on ? 'Pause' : 'Play'; }); };
  document.querySelectorAll('[data-move]').forEach(b => { b.onclick = () => { move(!moving); try { localStorage.setItem('mae5020-motion', moving ? 'on' : 'off'); } catch (e) { /* none */ } }; });
  document.querySelectorAll('.tile svg[id]').forEach(s => THUMBS.add(s, s.id.slice(3)));
  // a link to a part marks it
  const open = () => { const c = /^#part-\d+$/.test(location.hash) && $(location.hash.slice(1)); if (c) { document.querySelectorAll('.part.here').forEach(e => e.classList.remove('here')); c.classList.add('here'); } }; addEventListener('hashchange', open); open();
  move(moving);
})();
