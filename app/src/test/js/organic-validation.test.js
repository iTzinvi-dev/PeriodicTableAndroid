const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');

const file = 'app/src/main/assets/site/js/organic.js';
let source = fs.readFileSync(file, 'utf8');
source = source.replace("  const root=document.getElementById('organic-visualizer');if(!root)return;", "  globalThis.organicTest={compounds,parse,layout,draw,chooseCompound,searchResults};const root=document.getElementById('organic-visualizer');if(!root)return;");
const context = { document: { getElementById: () => null }, console, Map, Set, Math, String, Object, Array };
vm.runInNewContext(source, context);
const { compounds, layout, draw, chooseCompound, searchResults } = context.organicTest;
const atomValence = { C: 4, H: 1, O: 2, N: 3, F: 1, Cl: 1, Br: 1, I: 1, S: 2, P: 3 };
const find = name => compounds.find(m => m.name === name);

test('database formulas, valencies, masses, and connectivity validate', () => {
  assert.equal(compounds.length, 141);
  for (const m of compounds) {
    assert.equal(m.formula, m.expectedFormula, `${m.name}: formula`);
    assert.ok(m.condensed, `${m.name}: condensed formula`);
    const seen = new Set([0]), queue = [0];
    while (queue.length) for (const [j] of m.graph.adj[queue.shift()]) if (!seen.has(j)) { seen.add(j); queue.push(j); }
    assert.equal(seen.size, m.graph.atoms.length, `${m.name}: connected graph`);
    for (let i = 0; i < m.graph.atoms.length; i++) {
      const order = m.graph.adj[i].reduce((sum, [, bond]) => sum + bond, 0) + m.graph.hydrogens[i];
      assert.equal(order, atomValence[m.graph.atoms[i].el], `${m.name}: valence at atom ${i}`);
    }
    const calculatedMass = Object.entries(m.counts).reduce((sum, [el, count]) => sum + ({ C:12.011,H:1.008,O:15.999,N:14.007,F:18.998,Cl:35.45,Br:79.904,I:126.904,S:32.06,P:30.974 }[el] || 0) * count, 0);
    assert.ok(Math.abs(calculatedMass - m.mass) < 1e-8, `${m.name}: mass`);
    const expanded = draw(m, 'expanded');
    assert.equal((expanded.match(/<text /g) || []).length, m.graph.atoms.length + m.graph.hydrogens.reduce((a,b)=>a+b,0), `${m.name}: expanded atoms`);
    const renderedBondCount=m.graph.bonds.reduce((sum,b,index)=>sum+(b[2]===1.5?(index%2===0?2:1):b[2]),0)+m.graph.hydrogens.reduce((a,b)=>a+b,0);
    assert.equal((expanded.match(/<line /g) || []).length, renderedBondCount, `${m.name}: expanded bonds`);
  }
});

test('carboxylic acid and selected regression graphs retain their required bonds', () => {
  for (const [name, carbons] of [['Methanoic acid',1],['Ethanoic acid',2],['Propanoic acid',3],['Butanoic acid',4],['Pentanoic acid',5]]) {
    const m=find(name), g=m.graph;
    assert.equal(m.counts.C, carbons, `${name}: carbon count`);
    const carbonyl=g.atoms.findIndex((a,i)=>a.el==='C'&&g.adj[i].filter(([j])=>g.atoms[j].el==='O').length===2);
    assert.notEqual(carbonyl,-1,`${name}: carbonyl carbon`);
    const oxygens=g.adj[carbonyl].filter(([j])=>g.atoms[j].el==='O');
    assert.deepEqual(Array.from(oxygens,( [,order])=>order).sort(),[1,2],`${name}: carbonyl and hydroxyl bonds`);
    assert.equal(g.adj[carbonyl].filter(([j])=>g.atoms[j].el==='C').length,carbons===1?0:1,`${name}: terminal carboxyl carbon`);
    const hydroxyl=oxygens.find(([,order])=>order===1)[0];
    assert.equal(g.hydrogens[hydroxyl],1,`${name}: hydroxyl hydrogen`);
    assert.equal(g.atoms.filter(a=>a.el==='O').length, 2, `${name}: both oxygens`);
    assert.equal(g.bonds.length, g.atoms.length - 1, `${name}: connected acid graph`);
  }
  const butanone=find('Butan-2-one').graph,ketoneC=butanone.atoms.findIndex((a,i)=>a.el==='C'&&butanone.adj[i].some(([j,o])=>butanone.atoms[j].el==='O'&&o===2));
  assert.equal(butanone.adj[ketoneC].filter(([j])=>butanone.atoms[j].el==='C').length,2,'butan-2-one internal carbonyl');
  const ester=find('Methyl ethanoate').graph,esterC=ester.atoms.findIndex((a,i)=>a.el==='C'&&ester.adj[i].some(([j,o])=>ester.atoms[j].el==='O'&&o===2));
  assert.equal(ester.adj[esterC].filter(([j])=>ester.atoms[j].el==='O').length,2,'ester carbonyl and linking oxygen');
  const benzene=find('Benzene').graph;assert.equal(benzene.atoms.length,6);assert.equal(benzene.bonds.filter(b=>b[2]===2).length,3);assert.ok(benzene.bonds.every(([a,b])=>benzene.adj[a].some(([j])=>j===b)));
  for (const name of ['Butan-2-one','Methyl ethanoate','Propan-1-ol','Propan-2-ol','Ethanal','But-1-ene','But-1-yne','Benzene','Phenol','Aniline']) assert.ok(find(name), `${name}: regression entry`);
});

test('new Organic Structures session defaults to Condensed with a Choose one placeholder',()=>{
  assert.match(source,/let selected=null,mode='condensed'/);
  assert.match(source,/<option value="">Choose one<\/option>/);
  assert.match(source,/Select a compound to view its structure\./);
});

test('search auto-selection chooses first match, clear preserves valid selection, and empty results clear it',()=>{
  const [first,second]=compounds;
  assert.equal(chooseCompound([first,second],null,true),first);
  assert.equal(chooseCompound([first,second],second,true),first);
  assert.equal(chooseCompound([first,second],second,false),second);
  assert.equal(chooseCompound([],second,true),null);
  assert.equal(chooseCompound([first,second],null,false),null);
});

test('search is global, category lists sort by carbon count then IUPAC name',()=>{
  assert.ok(searchResults('ethanol','Alkanes').some(m=>m.name==='Ethanol'));
  assert.ok(searchResults('benzene','Alcohols').some(m=>m.name==='Benzene'));
  assert.ok(searchResults('ethanoicacid','Ketones').some(m=>m.name==='Ethanoic acid'));
  for(const [category] of [['Alkanes'],['Alkenes'],['Alcohols'],['Carboxylic Acids']]){
    const items=searchResults('',category);
    for(let i=1;i<items.length;i++){
      assert.ok(items[i-1].counts.C<=items[i].counts.C,`${category}: carbon order`);
      if(items[i-1].counts.C===items[i].counts.C)assert.ok(items[i-1].iupac.localeCompare(items[i].iupac)<=0,`${category}: IUPAC tiebreak`);
    }
  }
});

test('Quantum Numbers stripes all ten global rows without shading merged columns',()=>{
  const css=fs.readFileSync('app/src/main/assets/site/css/quantum-numbers.css','utf8');
  const html=fs.readFileSync('app/src/main/assets/site/quantum-numbers.html','utf8');
  assert.match(css,/\.quantum-table thead th\s*\{[^}]*background: rgba\(var\(--blockquote-color\), \.06\)/s);
  assert.match(css,/tbody tr:nth-child\(odd\) td:not\(\.quantum-merged\)/);
  assert.match(css,/tbody tr:nth-child\(even\) td:not\(\.quantum-merged\)/);
  assert.doesNotMatch(css,/tbody tr:nth-child\((?:odd|even)\) td:nth-child/);
  const body=html.match(/<tbody[^>]*>([\s\S]*?)<\/tbody>/)?.[1]||'';
  assert.equal((body.match(/<tr>/g)||[]).length,10);
  for(const span of [1,2,3,4])assert.ok(html.includes(`rowspan='${span}'`));
});

test('ordinary alkane backbones zigzag from the molecular graph', () => {
  for (const [name, expected] of [['Ethane',1],['Propane',2],['Butane',3],['Pentane',4],['Hexane',5]]) {
    const points=layout(find(name).graph);
    assert.equal(points.length,expected+1);
    for(let i=1;i<points.length-1;i++) assert.notEqual(points[i][1],points[i+1][1],`${name}: alternating backbone`);
  }
});
