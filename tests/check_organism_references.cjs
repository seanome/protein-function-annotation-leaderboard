// Every page must use its own pair estimate; malformed or substituted ages fail closed.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const O = require('../docs/assets/organism.js');
const S = JSON.parse(fs.readFileSync('docs/data/organism/strata.json'));
const pairs = JSON.parse(fs.readFileSync('docs/data/organism/pairs.json'));
const records = fs.readFileSync('data/organism/lookups.jsonl', 'utf8').trim().split('\n').map(JSON.parse);
let supported = 0, withheld = 0;
for (const L of records) {
  const A = O.computeAnswer(L, S);
  if (L.relative) { assert(L.relative.entries >= 100); assert.notEqual(L.relative.taxid, L.taxid); }
  const age = O.pairAge(L.taxid, L.relative?.taxid, pairs);
  assert.equal(A.cards.relative?.mya ?? null, age?.value ?? null, L.name);
  const html = O.renderAnswer(A, S);
  assert(!html.includes('The closest species'));
  assert(!html.includes('so expect a share like that'));
  assert(html.includes('Reference selection:'));
  if (age) {
    supported++;
    const expected = S.relatives.filter(r => r.mya !== null).sort((a,b) => Math.abs(a.mya-age.value)-Math.abs(b.mya-age.value))[0];
    assert.equal(A.stratum.relative.id, expected.id);
  } else {
    withheld++;
    assert.equal(A.stratum.relative, null, L.name);
    assert.deepEqual(A.verdict, [], L.name);
    assert.equal(A.expected_label_fraction_est, null, L.name);
    assert.deepEqual(A.curve, [], L.name);
    assert.equal(A.upset, null, L.name);
    assert(html.includes('Age unavailable'));
    assert(!html.includes('then the ranked benchmark tools'));
    assert(!html.includes('class="verdict"'));
  }
}
const mono = records.find(r => r.taxid === 81824);
for (const bad of [
  {value:1164,method:'node_pair',node:33154,pair:[9606,4932]},
  {value:1164,method:'node',node:33154},
  {value:1164,method:'pairwise',between:[9606,4932]},
  {value:1164,method:'pairwise',between:[81824,81824]},
  {value:NaN,method:'pairwise',between:[81824,9606]},
  {value:-1,method:'pairwise',between:[81824,9606]},
]) {
  const A = O.computeAnswer({...mono,mya:bad},S);
  assert.equal(A.cards.relative.mya,null);
  assert.deepEqual(A.verdict,[]);
  assert.equal(A.expected_label_fraction_est,null);
}
assert.equal(O.pairAge(81824,9606,{ages:{'4932:9606':1164}}),null);
assert.equal(O.pairAge(9606,9598,pairs).value,O.pairAge(9598,9606,pairs).value);
console.log(`${records.length} pages: ${supported} exact-pair estimates; ${withheld} withheld rankings. Substituted and invalid ages rejected.`);
