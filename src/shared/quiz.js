/* Questions with a few choices and a reply to each of them. A wrong choice says why, and the reader can choose again.
   The answers of the starting check (the questions in a .qset) are kept in this browser; those of the other questions are not. */
(() => {
  const KEY = 'mae5020-check', all = [...document.querySelectorAll('.quiz')], sets = [...document.querySelectorAll('.qset')]; let kept = {};
  if (sets.length) try { kept = JSON.parse(localStorage.getItem(KEY)) || {}; } catch (e) { /* none */ }
  const keep = () => { try { localStorage.setItem(KEY, JSON.stringify(kept)); } catch (e) { /* private window: the answers stay until the page is closed */ } };
  const el = (tag, text, more) => Object.assign(document.createElement(tag), { textContent: text }, more);
  all.forEach(q => {
    const l = [...q.querySelectorAll('button')], out = q.querySelector('.rep'), set = q.closest('.qset'), id = set && q.dataset.b;
    if (set) { const b = el('button', 'I do not know', { type: 'button' }), t = document.createElement('template'); b.setAttribute('aria-pressed', 'false'); b.dataset.pass = ''; t.content.append('This is useful to know. The module of this part explains it. Choose an answer now, if you like, and read the reply.'); q.querySelector('.picks').append(b, t); l.push(b); }
    const show = i => {
      const b = l[i], right = b.dataset.right != null, w = el('b', right ? 'Right. ' : b.dataset.pass != null ? 'Noted. ' : 'Not quite. ');
      l.forEach(o => { o.setAttribute('aria-pressed', o === b); }); if (b.dataset.pass == null) b.classList.add(right ? 'ok' : 'no'); out.replaceChildren(w, b.nextElementSibling.content.cloneNode(true));
    };
    l.forEach((b, i) => { b.onclick = () => { if (!q.dataset.first) q.dataset.first = b.dataset.right != null ? 'yes' : 'no'; show(i); out.scrollIntoView({ block: 'nearest' }); if (set) { kept[id] = [q.dataset.first, i]; keep(); score(set); plan(); } }; });
    const was = id && kept[id]; if (Array.isArray(was) && l[was[1]]) { q.dataset.first = was[0] === 'yes' ? 'yes' : 'no'; show(was[1]); }
  });
  // the first choice of each question counts, and the line below a part says whether to repeat it
  const link = set => el('a', set.dataset.page, { className: 'inl', href: set.dataset.to });
  function count(set) { const l = [...set.querySelectorAll('.quiz')]; return { of: l.length, done: l.filter(q => q.dataset.first).length, good: l.filter(q => q.dataset.first === 'yes').length }; }
  function score(set) {
    const c = count(set), out = set.querySelector('.score'); if (!c.done) return; if (c.done < c.of) { out.textContent = `${c.done} of ${c.of} answered.`; return; }
    out.replaceChildren(el('b', `${set.dataset.title}: ${c.good} of ${c.of} at the first try. `), c.good >= c.of - 1 ? 'You can skip this module, or use it to look things up: ' : 'Work through this module: ', link(set), '.');
  }
  // the plan: the modules to repeat, in the order in which the course needs them
  const WHEN = { Python: 'this week, before homework 1', Statistics: 'before homework 2', 'Linear algebra': 'before Monday of week 3', Calculus: 'before Monday of week 3' };
  function plan() {
    const box = document.getElementById('plan'); if (!box) return; const l = sets.map(set => ({ set, ...count(set) })), open = l.filter(x => x.done < x.of); if (!l.some(x => x.done)) return;
    const weak = Object.keys(WHEN).map(k => l.find(x => x.set.dataset.title === k)).filter(x => x && x.done === x.of && x.good < x.of - 1), p = el('p', ''), again = el('button', 'Clear my answers', { type: 'button', className: 'btn' }), kids = [p];
    p.append(el('b', open.length ? 'Your plan so far. ' : 'Your plan. '), open.length ? `Not finished yet: ${open.map(x => x.set.dataset.title).join(', ')}. ` : '', weak.length ? `Repeat ${weak.length === 1 ? 'one module' : weak.length + ' modules'}, about one to two hours each:` : open.length ? '' : 'You need no module. Go on with the sections of week 1.');
    if (weak.length) { const ol = document.createElement('ol'); weak.forEach(x => { const li = document.createElement('li'); li.append(link(x.set), ', ' + WHEN[x.set.dataset.title]); ol.append(li); }); kids.push(ol); }
    again.onclick = () => { if (!confirm('Clear all answers of this check?')) return; kept = {}; try { localStorage.removeItem(KEY); } catch (e) { /* none */ } location.reload(); };
    box.replaceChildren(...kids, again);
  }
  sets.forEach(score); plan();
})();
