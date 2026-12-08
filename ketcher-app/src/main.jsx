import React from 'react';
import { createRoot } from 'react-dom/client';
import { Editor } from 'ketcher-react';
import { StandaloneStructServiceProvider } from 'ketcher-standalone';
import 'ketcher-react/dist/index.css';

const structServiceProvider = new StandaloneStructServiceProvider();

function notifyReady() {
  try {
    window.parent.postMessage({ type: 'ketcher-ready' }, window.location.origin);
  } catch (e) {
    /* parent may be unavailable in direct view */
  }
}

function notifyError(message) {
  try {
    window.parent.postMessage({ type: 'ketcher-error', message: String(message) }, window.location.origin);
  } catch (e) {
    /* ignore */
  }
  // eslint-disable-next-line no-console
  console.error('[ketcher]', message);
}

// Surface boot/render failures to the parent page instead of hanging silently.
window.addEventListener('error', (ev) => notifyError(ev.message || ev.error));
window.addEventListener('unhandledrejection', (ev) => notifyError(ev.reason));

function onInit(ketcher) {
  window.ketcher = ketcher;
  window.ketcherReady = true;
  const params = new URLSearchParams(window.location.search);
  const initial = params.get('smiles');
  if (initial) {
    Promise.resolve(ketcher.setMolecule(initial)).catch(() => {});
  }
  notifyReady();
}

function onError(message) {
  notifyError(message);
}

createRoot(document.getElementById('root')).render(
  <Editor
    staticResourcesUrl={''}
    structServiceProvider={structServiceProvider}
    onInit={onInit}
    errorHandler={onError}
    disableMacromoleculesEditor={true}
  />,
);
