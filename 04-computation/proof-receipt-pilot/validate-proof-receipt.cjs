#!/usr/bin/env node
'use strict';
const fs = require('node:fs');
const topKeys = ['version','target_id','target_status','claim','evidence','status'];
const claimKeys = ['id','scope_id','scope_kind','text'];
const evKeys = ['claim_id','scope_id','tier','artifact','replay','obligations'];
const pinKeys = ['repo','path','commit','blob'];
const replayKeys = ['status','command','output_sha256'];
const tiers = new Map([
  ['reported','candidate'], ['finite-check','finite-only'],
  ['written-proof','proved-at-scope'], ['formal-proof','proved-at-scope'],
]);
const fields = (v,k) => v && typeof v === 'object' && !Array.isArray(v)
  && Object.keys(v).length === k.length && k.every(x => Object.hasOwn(v,x));
const line = s => typeof s === 'string' && s.trim().length > 0;
const key = s => typeof s === 'string' && /^[a-z0-9][a-z0-9./-]*$/.test(s);
const sha = s => typeof s === 'string' && /^[0-9a-f]{40}$/.test(s) && !/^0+$/.test(s);
const digest = s => typeof s === 'string' && /^[0-9a-f]{64}$/.test(s) && !/^0+$/.test(s);
function validate(card) {
  const errors = [];
  const check = (yes, why) => { if (!yes) errors.push(why); };
  if (!fields(card,topKeys)) return ['unexpected or missing receipt keys'];
  check(card.version === 1,'version must be 1');
  check(key(card.target_id),'invalid target id');
  check(['open','settled'].includes(card.target_status),'invalid target status');
  const {claim:c,evidence:e}=card;
  if (!fields(c,claimKeys) || !fields(e,evKeys)) return [...errors,'invalid claim/evidence keys'];
  check(key(c.id) && key(c.scope_id) && line(c.text),'missing claim identity or statement');
  check(['whole-target','restricted'].includes(c.scope_kind),'invalid scope kind');
  check(c.id === e.claim_id && c.scope_id === e.scope_id,'evidence must name the exact claim and scope');
  const expected = tiers.get(e.tier);
  check(expected && card.status === expected,'status cannot outrank or overwrite evidence tier');
  if (c.scope_kind === 'whole-target') {
    check(c.scope_id === card.target_id,'whole scope must exactly match target id');
  } else {
    check(c.scope_id !== card.target_id,'restricted scope must have a separate id');
  }
  if (card.target_status === 'settled') {
    check(c.scope_kind === 'whole-target' && expected === 'proved-at-scope',
      'restricted, reported or finite evidence cannot settle the target');
  }
  check(Array.isArray(e.obligations) && e.obligations.every(line),'obligations must be nonempty strings');
  const p=e.artifact;
  check(fields(p,pinKeys) && typeof p.repo === 'string' && /^[\w.-]+\/[\w.-]+$/.test(p.repo)
    && typeof p.path === 'string' && p.path.split('/').every(x => /^[\w.-]+$/.test(x) && x !== '.' && x !== '..')
    && sha(p.commit) && sha(p.blob),'artifact must give repository, safe path, full commit and blob SHAs');
  const r=e.replay;
  if (!fields(r,replayKeys)) return [...errors,'missing replay record'];
  if (r.status === 'recorded') {
    check(line(r.command) && digest(r.output_sha256),'recorded replay requires command and output SHA-256');
  } else if (r.status === 'pending' || r.status === 'not-applicable') {
    check(r.output_sha256 === null && (r.command === null || line(r.command)),'unrun replay cannot claim an output digest');
    check(Array.isArray(e.obligations) && e.obligations.some(line),'unrun replay requires an explicit obligation or rationale');
  } else {
    errors.push('invalid replay status');
  }
  if (e.tier === 'formal-proof' || e.tier === 'finite-check') {
    check(r.status === 'recorded','formal and finite replay evidence require a recorded replay');
  }
  return errors;
}
function run(args, read, out, err) {
  if (!args.length) { err('usage: validate-proof-receipt.cjs CARD.json [...]'); return 2; }
  let status=0;
  for (const path of args) {
    try {
      const errors=validate(JSON.parse(read(path)));
      if (errors.length) { errors.forEach(s=>err(path+': '+s)); status=1; }
      else out(path+': structurally valid; proof not checked');
    } catch (e) { err(path+': '+e.message); status=1; }
  }
  return status;
}
module.exports={validate,run};
if (require.main===module) process.exitCode=run(
  process.argv.slice(2), path=>fs.readFileSync(path,'utf8'), console.log, console.error);
