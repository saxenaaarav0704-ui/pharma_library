import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';

const __dirname = path.dirname(fileURLToPath(import.meta.url));

// Dev-only shim: the Indigo bundle inside ketcher-standalone carries a Node
// `util` polyfill that reads `process.env.NODE_DEBUG` at import time. The
// production build rewrites those references at bundle time, the dev server
// does not, so the editor would die with "process is not defined" in dev.
// `apply: 'serve'` keeps this out of the built editor entirely.
function processShim() {
  return {
    name: 'process-shim',
    apply: 'serve',
    transformIndexHtml() {
      return [
        {
          tag: 'script',
          injectTo: 'head-prepend',
          children: `window.process = window.process || {
            env: { NODE_ENV: 'development' },
            pid: 0,
            platform: 'browser',
            version: '',
            nextTick: (fn, ...args) => queueMicrotask(() => fn(...args)),
            emitWarning: (w) => console.warn(w),
            stdout: { isTTY: false, write: (s) => console.log(s) },
            stderr: { isTTY: false, write: (s) => console.error(s) },
          };`,
        },
      ];
    },
  };
}

export default defineConfig({
  plugins: [react(), processShim()],
  base: './',
  // Some Node-oriented deps reference the `global` object; map it to globalThis.
  define: { global: 'globalThis' },
  resolve: {
    // Ketcher imports Node's 'events' (EventEmitter). Browsers have no such
    // module, so force the installed browser-compatible polyfill instead of
    // letting the bundler externalize it into a broken stub.
    alias: {
      events: path.resolve(__dirname, 'node_modules/events/events.js'),
    },
  },
  build: {
    outDir: '../static/ketcher',
    emptyOutDir: true,
    chunkSizeWarningLimit: 8000,
    reportCompressedSize: false,
  },
});
