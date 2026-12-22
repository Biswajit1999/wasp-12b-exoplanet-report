// Coding-assisted reproducibility gate: pinned input bytes and numerical result regression.
const assert=require('node:assert/strict'),fs=require('node:fs'),crypto=require('node:crypto'),cp=require('node:child_process'),path=require('node:path');
const root=path.resolve(__dirname,'..');const expected=JSON.parse(fs.readFileSync(path.join(root,"research/timing-forecast.json"),'utf8'));
const inputs=["data/leonardi2024_literature_timings.tsv"];const hashes=expected.inputBlobs||[expected.inputBlob];assert.equal(hashes.length,inputs.length);for(let i=0;i<inputs.length;i++){const b=fs.readFileSync(path.join(root,inputs[i]));const sha=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');assert.equal(sha,hashes[i],inputs[i]);}
const actual=JSON.parse(cp.execFileSync(process.execPath,[path.join(root,"scripts/audit_timing_forecast.cjs")],{cwd:root,encoding:'utf8',maxBuffer:10*1024*1024}));
function compare(a,b,k){if(typeof a==='number'){assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=1e-6*Math.max(1,Math.abs(b)),k);}else if(a&&typeof a==='object'){assert.deepEqual(Object.keys(a),Object.keys(b),k);for(const p of Object.keys(a))compare(a[p],b[p],k+'.'+p);}else assert.equal(a,b,k);}
const {inputBlob,inputBlobs,files,...ref}=expected;compare(actual,ref,'result');
assert.equal(actual.n,379); assert.equal(actual.unique_epochs,315); assert.equal(actual.scenarios.length,9); for(const s of actual.scenarios){assert.equal(s.train+s.test,379);assert.ok(s.quadratic.rms_s<s.linear.rms_s);assert.ok(s.training_pdot_ms_yr<0);}
console.log('Pinned observations, numerical replay and scientific invariants passed');
