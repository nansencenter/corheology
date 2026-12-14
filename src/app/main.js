// Entry point of the user interface. Stage 0: tab switching and button states only.
// The model itself (mesh, physics, rheology) is added in later stages.

const tabs = document.querySelectorAll('#tabs [role="tab"]');
for (const tab of tabs) {
  tab.addEventListener('click', () => {
    for (const t of tabs) {
      const on = t === tab;
      t.setAttribute('aria-selected', on);
      document.getElementById('tab-' + t.dataset.tab).hidden = !on;
    }
  });
}

const run = document.getElementById('run');
const stop = document.getElementById('stop');
const restart = document.getElementById('restart');

function setRunning(running) {
  run.disabled = running;
  stop.disabled = !running;
}

run.addEventListener('click', () => setRunning(true));
stop.addEventListener('click', () => setRunning(false));
restart.addEventListener('click', () => {
  setRunning(false);
  document.getElementById('clock').textContent = 't = 0 h';
});
