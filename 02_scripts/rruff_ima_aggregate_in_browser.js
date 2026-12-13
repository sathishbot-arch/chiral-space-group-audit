/*
rruff_ima_aggregate_in_browser.js
---------------------------------
Counts, for the IMA-approved mineral species of the RRUFF project, how many are in Sohncke,
non-centrosymmetric non-Sohncke and centrosymmetric space groups.  The numbers go into
01_input/rruff_ima_species_class_counts.csv, rruff_ima_coverage.csv and
rruff_biomineral_crosscheck.csv (typed in from the output of this snippet on 13 Dec 2026).

Why a browser snippet and not a Python script: https://www.rruff.net/ima-mineral-list/ asks
visitors to confirm that they are human, so the list cannot be fetched by a script.  The page
itself loads the whole list (variables cellparams, sg_location, mineral_keys).

How to rerun
  1. Open https://www.rruff.net/ima-mineral-list/ in a browser, pass the check, and leave
     "IMA Approved Minerals Only" ticked.  Wait until the list of names is shown.
  2. Open the developer console (F12), paste this file and press Enter.
  3. The returned object holds the counts.  The list changes as minerals are added, so a later
     run will not give exactly the numbers of 13 Dec 2026.

What it does
  - One cell-parameter record = one line of cellparams[mineral][record]; field 17 is the
    space-group symbol, fields 13 and 14 are pressure and temperature.
  - A symbol is turned into a space-group number with the page's own table (sg_location).
    Symbols that this table leaves without a number are mapped with EXTRA below
    (01_input/rruff_symbols_mapped_by_hand.csv).
  - Classes (S = Sohncke, C = centrosymmetric, N = neither) are the sets used everywhere in
    this package (gemmi 0.7.5; 03_output/space_groups_230_properties.csv).
  - Per species: "majority" = class with most records (a tie between classes is counted as
    "tie"); "unanimous" = all records in one class; "anyS" = at least one Sohncke record.
  - Two record filters: all records, and "ambient" (pressure not above 0.001 GPa and
    temperature between 273 and 323 K where these are given).
*/
(() => {
  const S = new Set([1,3,4,5,16,17,18,19,20,21,22,23,24,75,76,77,78,79,80,89,90,91,92,93,94,95,96,97,98,143,144,145,146,149,150,151,152,153,154,155,168,169,170,171,172,173,177,178,179,180,181,182,195,196,197,198,199,207,208,209,210,211,212,213,214]);
  const C = new Set([2,10,11,12,13,14,15,47,48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,70,71,72,73,74,83,84,85,86,87,88,123,124,125,126,127,128,129,130,131,132,133,134,135,136,137,138,139,140,141,142,147,148,162,163,164,165,166,167,175,176,191,192,193,194,200,201,202,203,204,205,206,221,222,223,224,225,226,227,228,229,230]);
  const E = new Set([76,78,91,92,95,96,144,145,151,152,153,154,169,170,171,172,178,179,180,181,212,213]);
  const EXTRA = {"I2/m":12,"B2_1/d":14,"B2_1/m":11,"Fm-3m":225,"F2/d":15,"I2/c":15,"P2/n":13,"I2/a":15,"Fd-3m":227,"Pn":7,"F2/m":12,"F2mm":42,"Imab":72,"Pm-3m":221,"F2":5,"I2":5,"Fd":9,"Im-3m":229,"A2/n":15,"Ib":9,"Ia":9,"Im":8,"C2_1/d":14,"P-4b2":117,"I2/b":15,"B2/n":15,"C2/a":15,"P21/c":14,"Pa-3":205,"Fd-3":203,"Fd-3c":228,"Cmce":64,"C2_1/m":12};
  const cls = n => S.has(n) ? 'S' : C.has(n) ? 'C' : 'N';
  const norm = s => (s || '').trim();
  let usedExtra = 0, unmapped = {};
  const sgnum = s => { s = norm(s); if (!s) return null; let n = Number(sg_location[s]); if (!(n >= 1)) n = Number(sg_location[s.replace(/_/g, '')]); if (!(n >= 1)) { n = EXTRA[s]; if (n) usedExtra++; } if (!(n >= 1)) { unmapped[s] = (unmapped[s] || 0) + 1; return null; } return n; };
  const ambient = f => {
    const p = norm(f[12]), t = norm(f[13]);
    if (p) { const m = p.match(/^(-?[0-9.]+)\s*([A-Za-z]+)?/); if (m) { const v = parseFloat(m[1]); const u = (m[2] || '').toLowerCase(); const g = u === 'gpa' ? v : u === 'kbar' ? v * 0.1 : u === 'mpa' ? v * 1e-3 : u === 'kpa' ? v * 1e-6 : (u === 'atm' || u === 'bar') ? v * 1e-4 : v; if (g > 0.001) return false; } }
    if (t) { const m = t.match(/^(-?[0-9.]+)(\([0-9]+\))?\s*([A-Za-z]+)?/); if (m) { let v = parseFloat(m[1]); const u = (m[3] || '').toLowerCase(); let k = u === 'k' ? v : u === 'c' ? v + 273.15 : (v > 150 ? v : v + 273.15); if (k < 273 || k > 323.2) return false; } }
    return true;
  };
  const keys = [...document.querySelectorAll('li[id^="ima_mineral_"]')].map(li => li.id.replace('ima_mineral_', ''));
  const mk = () => ({ species: 0, records: 0, unanimous: { S: 0, N: 0, C: 0 }, not_unanimous: 0, majority: { S: 0, N: 0, C: 0, tie: 0 }, anyS: 0, any_no_inversion: 0, majority_S_enantiomorphic: 0, sg_modal: {} });
  const res = { all: mk(), ambient: mk() }; const names = { majS: [], otherWithS: [] }; let noRecords = 0, recordsTotal = 0, noSg = 0; const per = {};
  for (const k of keys) {
    const recs = cellparams[k]; if (!recs) { noRecords++; continue; }
    recordsTotal += Object.keys(recs).length;
    for (const mode of ['all', 'ambient']) {
      const cnt = {}; let n = 0;
      for (const r of Object.values(recs)) { const f = r.split('|'); if (mode === 'ambient' && !ambient(f)) continue; const g = sgnum(f[16]); if (!g) continue; cnt[g] = (cnt[g] || 0) + 1; n++; }
      if (!n) { if (mode === 'all') noSg++; continue; }
      const R = res[mode]; R.species++; R.records += n;
      const cc = { S: 0, N: 0, C: 0 }; for (const [g, c] of Object.entries(cnt)) cc[cls(Number(g))] += c;
      const present = Object.keys(cc).filter(x => cc[x] > 0);
      if (present.length === 1) R.unanimous[present[0]]++; else R.not_unanimous++;
      const mx = Math.max(cc.S, cc.N, cc.C); const top = Object.keys(cc).filter(x => cc[x] === mx); const maj = top.length === 1 ? top[0] : 'tie'; R.majority[maj]++;
      if (cc.S > 0) R.anyS++; if (cc.S + cc.N > 0) R.any_no_inversion++;
      const sgs = Object.entries(cnt).sort((a, b) => b[1] - a[1] || a[0] - b[0]);
      const modal = sgs.length === 1 || sgs[0][1] > sgs[1][1] ? sgs[0][0] : 'tie'; R.sg_modal[modal] = (R.sg_modal[modal] || 0) + 1;
      if (maj === 'S' && E.has(Number(sgs.filter(x => S.has(Number(x[0])))[0][0]))) R.majority_S_enantiomorphic++;
      if (mode === 'all') { per[mineral_keys[k]] = sgs.map(x => x[0] + 'x' + x[1]).join(','); const nm = mineral_keys[k];
        if (maj === 'S') names.majS.push(nm + ':' + sgs.filter(x => S.has(Number(x[0]))).map(x => x[0]).join('/') + (present.length > 1 ? '*' : '')); else if (cc.S > 0) names.otherWithS.push(nm + '(' + sgs.map(x => x[0] + 'x' + x[1]).join(',') + ')'); }
    }
  }
  // per[name] = "space-group number x records, ..." for every species; names.majS = species counted as Sohncke
  window.__rruff = { res, names, per };
  return { approved_species_listed: keys.length, species_without_cell_records: noRecords, species_with_records_but_no_space_group: noSg,
           cell_records_of_approved_species: recordsTotal, still_unmapped: unmapped, all: res.all, ambient: res.ambient };
})()
