// Cross-origin isolation for static hosting (GitHub Pages, python -m http.server).
//
// The model's threads share memory (SharedArrayBuffer), which browsers allow
// only on pages served with the headers
//   Cross-Origin-Opener-Policy: same-origin
//   Cross-Origin-Embedder-Policy: require-corp
// Static hosts cannot set headers, so this service worker adds them to every
// response of the site. The same file does both jobs:
//   - loaded by the page (<script src="coi-sw.js">): registers itself as the
//     service worker and reloads the page once, so that the page is served
//     through it;
//   - running as the service worker: copies each response, adding the headers.
//     It also asks the server whether cached files are still current
//     (cache: 'no-cache', answered with a short "not modified" when they are),
//     so that after an update the page and its modules never mix versions.
// If isolation still fails (old browser, private mode), the page runs normally
// and the model uses one thread. The approach follows coi-serviceworker
// (Guido Zuidhof, MIT licence).

if (typeof window === 'undefined') {
  // --- service worker -------------------------------------------------------
  self.addEventListener('install', () => self.skipWaiting());
  self.addEventListener('activate', e => e.waitUntil(self.clients.claim()));
  self.addEventListener('fetch', e => {
    const r = e.request;
    if (r.cache === 'only-if-cached' && r.mode !== 'same-origin') return;
    const fresh = r.mode === 'navigate' || new URL(r.url).origin !== self.location.origin
      ? r : new Request(r, { cache: 'no-cache' });
    e.respondWith(fetch(fresh).then(res => {
      if (res.status === 0) return res;           // opaque: cannot be changed
      const headers = new Headers(res.headers);
      headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
      headers.set('Cross-Origin-Opener-Policy', 'same-origin');
      headers.set('Cross-Origin-Resource-Policy', 'same-origin');
      return new Response(res.body, { status: res.status, statusText: res.statusText, headers });
    }));
  });
} else if (!window.crossOriginIsolated && window.isSecureContext && 'serviceWorker' in navigator) {
  // --- page ---------------------------------------------------------------
  const KEY = 'corheology.coi-reload';
  navigator.serviceWorker.register(document.currentScript.src).then(reg => {
    // reload once when the worker is in charge; never loop if isolation fails
    if (sessionStorage.getItem(KEY)) return;
    const reload = () => { sessionStorage.setItem(KEY, '1'); location.reload(); };
    if (navigator.serviceWorker.controller) reload();     // controlled, yet not isolated: headers were missing
    else navigator.serviceWorker.addEventListener('controllerchange', reload);
    reg.update();
  }).catch(err => console.warn('corheology: no cross-origin isolation:', err.message));
} else if (window.crossOriginIsolated) {
  sessionStorage.removeItem('corheology.coi-reload');
}
