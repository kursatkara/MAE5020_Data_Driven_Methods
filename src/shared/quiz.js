/* Questions with a few choices and a reply to each of them. A wrong choice says why, and the reader can choose again. Nothing is kept. */
document.querySelectorAll('.quiz').forEach(q => {
  const l = [...q.querySelectorAll('button')], out = q.querySelector('.rep');
  const set = q.closest('.qset'); l.forEach(b => { b.onclick = () => {
    const right = b.dataset.right != null; if (!q.dataset.first) q.dataset.first = right ? 'yes' : 'no'; if (set) score(set); l.forEach(o => { o.setAttribute('aria-pressed', o === b); }); b.classList.add(right ? 'ok' : 'no');
    const w = document.createElement('b'); w.textContent = right ? 'Right. ' : 'Not quite. '; out.replaceChildren(w, b.nextElementSibling.content.cloneNode(true)); }; });
});
// the questions of the starting check stand in sets. The first choice of each one counts, and the line below a set says whether to repeat this part
function score(set) {
  const all = [...set.querySelectorAll('.quiz')], done = all.filter(q => q.dataset.first).length, good = all.filter(q => q.dataset.first === 'yes').length, out = set.querySelector('.score'); if (done < all.length) { out.textContent = `${done} of ${all.length} answered.`; return; }
  const a = Object.assign(document.createElement('a'), { className: 'inl', href: set.dataset.to, textContent: set.dataset.page }), b = document.createElement('b'); b.textContent = `${set.dataset.title}: ${good} of ${all.length} at the first try. `;
  out.replaceChildren(b, good >= all.length - 1 ? 'You can skip this module, or use it to look things up: ' : 'Take this module first: ', a, '.');
}
