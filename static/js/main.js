/* Single-page UI interactions (no tabs, no options) */
(function(){
  function toast(msg){
    let el = document.getElementById('toast');
    if(!el){
      el = document.createElement('div');
      el.id = 'toast';
      document.body.appendChild(el);
    }
    el.textContent = msg;
    el.classList.add('show');
    clearTimeout(el._t);
    el._t = setTimeout(()=>el.classList.remove('show'), 2200);
  }
  function copyText(t, label){
    const done = ()=>toast(label || 'Copied to clipboard');
    if(navigator.clipboard && navigator.clipboard.writeText){
      navigator.clipboard.writeText(t).then(done).catch(()=>fallback());
    } else fallback();
    function fallback(){
      const ta = document.createElement('textarea');
      ta.value = t; document.body.appendChild(ta); ta.select();
      try{ const ok = document.execCommand('copy'); if(ok) done(); }catch(e){}
      ta.remove();
    }
  }
  window.MIP = { toast, copyText };

  // After a server-side analysis, land on the results instead of the top
  document.addEventListener('DOMContentLoaded', ()=>{
    if(window._hasQuery){
      const r = document.getElementById('results');
      if(r) r.scrollIntoView();
    }
  });

  // Ketcher bridge (defined in search.html): async getSmiles/setMolecule/isReady
  function ketcherBridge(){ return window.KetcherBridge || null; }
  async function getEditorSmiles(){
    try{
      const B = ketcherBridge();
      if(B && B.isReady()) return ((await B.getSmiles()) || '').trim();
    }catch(e){}
    return '';
  }
  function setEditorSmiles(s){
    if(!s) return;
    try{
      const B = ketcherBridge();
      if(B && B.isReady()){ B.setMolecule(s).catch(()=>{}); return; }
    }catch(e){}
    // Editor not booted yet: queue it, applied on ready (see _onKetcherReady)
    window._pendingMolecule = s;
  }

  // Example buttons: fill SMILES box AND editor so both stay in sync.
  // Fragment examples also auto-switch the search-type toggle.
  document.querySelectorAll('[data-fill-smiles]').forEach(btn=>{
    btn.addEventListener('click', ()=>{
      const s = btn.getAttribute('data-fill-smiles');
      const forcedMode = btn.getAttribute('data-mode');
      if(forcedMode){
        const radio = document.querySelector('input[name="search_type"][value="'+forcedMode+'"]');
        if(radio){ radio.checked = true; radio.dispatchEvent(new Event('change')); }
      }
      const input = document.getElementById('smiles_input');
      if(input){ input.value = s; }
      setEditorSmiles(s);
      toast('Example loaded — hit ' + (forcedMode === 'substructure' ? 'Find' : 'Analyze'));
      const el = document.getElementById('input');
      if(el) el.scrollIntoView({behavior:'smooth'});
    });
  });

  // Copy buttons
  document.querySelectorAll('[data-copy]').forEach(btn=>{
    btn.addEventListener('click', ()=>copyText(btn.getAttribute('data-copy'), 'SMILES copied'));
  });

  // Clear both SMILES box + Ketcher canvas — and make sure the old
  // query can NOT creep back (textbox value, pending restore, auto
  // restore on iframe reload, or ?smiles= in the URL).
  const clearBtn = document.getElementById('clear_editor');
  if(clearBtn) clearBtn.addEventListener('click', ()=>{
    const si = document.getElementById('smiles_input');
    if(si) si.value='';
    // Forget everything that could re-inject the previous structure.
    window._initialSmiles = '';
    window._pendingMolecule = null;
    window._suppressRestore = true;
    // Drop a shareable ?smiles=... URL so refresh stays blank too.
    try{
      const u = new URL(window.location.href);
      if(u.searchParams.has('smiles')){
        u.searchParams.delete('smiles');
        window.history.replaceState({}, '', u.pathname + (u.search ? u.search : '') + u.hash);
      }
    }catch(e){}
    (async ()=>{
      try{
        const B = ketcherBridge();
        if(B && B.isReady() && typeof B.clear === 'function'){
          try{ await B.clear(); }catch(e){}
          const left = await getEditorSmiles();
          if(!(left && left.trim())){
            toast('Cleared — draw a new structure');
            return;
          }
          // Clear call didn't empty the canvas: reload the iframe as a
          // last resort. _suppressRestore (set above) guarantees the
          // reloaded editor stays blank instead of restoring the old query.
          const f = document.getElementById('ketcher_frame');
          if(f){
            window._ketcherReady = false;
            window._suppressRestore = true;
            f.style.display = 'none';
            const l = document.getElementById('ketcher_loader');
            if(l) l.style.display = 'grid';
            f.src = f.src.split('?')[0] + '?t=' + Date.now();
            toast('Editor reloading…');
            return;
          }
        } else if(!B || !B.isReady()){
          // Editor not booted yet: nothing on the canvas to clear.
          window._pendingMolecule = null;
        }
        toast('Cleared — draw a new structure');
      }catch(e){ toast('Cleared — draw a new structure'); }
    })();
  });

  // Single form: a structure the user actually DREW on the canvas wins over
  // stale text. But the results page auto-restores the previous query onto the
  // canvas; if that restored structure is untouched, it must NOT override a
  // new SMILES typed into the box (old bug: the restored molecule was silently
  // re-analyzed and the text box was overwritten).
  const mainForm = document.getElementById('mainForm');
  if(mainForm){
    const smilesBox = document.getElementById('smiles_input');
    window._textDirty = false;
    if(smilesBox) smilesBox.addEventListener('input', ()=>{ window._textDirty = true; });
    mainForm.addEventListener('submit', (e)=>{
      e.preventDefault();
      if(mainForm.dataset.busy) return;
      mainForm.dataset.busy = '1';
      const btn = e.submitter;
      if(btn) btn.classList.add('loading');
      (async ()=>{
        try{
          const smilesInput = document.getElementById('smiles_input');
          if(!smilesInput){ mainForm.submit(); return; }
          const editorSmiles = (await getEditorSmiles() || '').trim();
          const typed = (smilesInput.value || '').trim();
          // Baseline = structure this page placed on the canvas automatically.
          // A different value means the user drew/edited on the canvas.
          // If the baseline is not known yet, fall back to the text-edit flag:
          // always protect an explicitly typed query in that narrow window.
          const baseline = (window._canvasBaseline || '').trim();
          const canvasEdited = editorSmiles !== '' &&
                               (baseline !== '' ? editorSmiles !== baseline
                                                : !window._textDirty);
          if(canvasEdited){
            // User drew something (possibly new) — it wins over stale text.
            smilesInput.value = editorSmiles;
          } else if(!editorSmiles){
            // Canvas empty: require typed text.
            if(!typed){
              toast('Draw a molecule or type a SMILES string first');
              smilesInput.focus();
              return;
            }
          } else if(!typed){
            // Canvas still holds the restored query and the box is empty.
            smilesInput.value = editorSmiles;
          }
          // else: canvas untouched + typed text present -> submit the typed
          // query (new SMILES, name, edited example...), never the old one.
          mainForm.submit(); // native submit: bypasses this handler, no loop
        } finally {
          delete mainForm.dataset.busy;
          if(btn) btn.classList.remove('loading');
        }
      })();
    });
  }

  // Export analogs to CSV (client-side) — compound search
  document.querySelectorAll('#export_csv').forEach(exportBtn=>{
    exportBtn.addEventListener('click', ()=>{
      const rows = [['name','similarity','smiles','mw','solubility_estimate','journal','doi']];
      document.querySelectorAll('[data-comp-row]').forEach(r=>{
        rows.push([
          r.getAttribute('data-name')||'',
          r.getAttribute('data-sim')||'',
          r.getAttribute('data-smiles')||'',
          r.getAttribute('data-mw')||'',
          r.getAttribute('data-sol-est')||'',
          r.getAttribute('data-journal')||'',
          r.getAttribute('data-doi')||''
        ]);
      });
      const csv = rows.map(c=>c.map(v=>'"'+String(v).replace(/"/g,'""')+'"').join(',')).join('\n');
      const blob = new Blob([csv], {type:'text/csv'});
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = 'similar_compounds.csv';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href), 100);
      toast('CSV exported');
    });
  });

  // Export fragment matches to CSV (client-side) — substructure search
  // (also used by the compound-mode fragment fallback, so bind all)
  document.querySelectorAll('#export_frag_csv').forEach(exportFragBtn=>{
    exportFragBtn.addEventListener('click', ()=>{
      const rows = [['name','smiles','mw','solubility_estimate','journal','doi']];
      document.querySelectorAll('[data-frag-row]').forEach(r=>{
        rows.push([
          r.getAttribute('data-name')||'',
          r.getAttribute('data-smiles')||'',
          r.getAttribute('data-mw')||'',
          r.getAttribute('data-sol-est')||'',
          r.getAttribute('data-journal')||'',
          r.getAttribute('data-doi')||''
        ]);
      });
      const csv = rows.map(c=>c.map(v=>'"'+String(v).replace(/"/g,'""')+'"').join(',')).join('\n');
      const blob = new Blob([csv], {type:'text/csv'});
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = 'substructure_matches.csv';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href), 100);
      toast('CSV exported');
    });
  });

  // Click a result card (background, not buttons/links) → open tabular
  // detail page in a NEW browser tab.
  document.querySelectorAll('.comp-card').forEach(card=>{
    card.style.cursor = 'pointer';
    card.addEventListener('click', (e)=>{
      if(e.target.closest('a,button,input,textarea,select')) return;
      const link = card.querySelector('a[href^="/compound/"]');
      if(link) window.open(link.getAttribute('href'), '_blank', 'noopener');
    });
  });

  // "Analyze this" posts back preserving the intended search type
  document.querySelectorAll('[data-research]').forEach(b=>{
    b.addEventListener('click', ()=>{
      const s = b.getAttribute('data-research');
      const mode = b.getAttribute('data-mode') || 'compound';
      const f = document.createElement('form');
      f.method='POST'; f.action='/';
      const i = document.createElement('input');
      i.type='hidden'; i.name='smiles'; i.value=s;
      f.appendChild(i);
      const m = document.createElement('input');
      m.type='hidden'; m.name='search_type'; m.value=mode;
      f.appendChild(m); document.body.appendChild(f); f.submit();
    });
  });
})();
