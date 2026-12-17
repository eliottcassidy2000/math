# One 12-gap: exact common-residue ceilings 8, 33, 7

For a run of consecutive odd primes require all full gaps ≤10 except at most one 12. Require the *absolute* differences of adjacent half-gaps to have a common residue c mod 3. The unconditional ceilings at c=0,1,2 are **8,33,7** respectively. All three are sharp for all-prime-admissible templates. Both 8 and 7 are attained by actual consecutive primes, so only the middle ceiling remains conditional. Compare the [unmarked ceiling 82](https://github.com/eliottcassidy2000/math/blob/a372fcd177605d5289e52ef9b1427015e6556439/research/fermat-gilbreath-one-gap-twelve-exact-eighty-two.md) and the [no-defect ceilings 4,32,7](https://github.com/eliottcassidy2000/math/blob/8410b18329c2dcfe0dca541697309a1ae4a9b34d/research/gilbreath-cap-eight-through-fourteen-common-residue-prime-ceilings.md).

## Residue zero has an elementary proof and an actual witness

All half-gaps have the same residue. If that residue is nonzero, any three vertices above 3 fill mod 3. Otherwise the full gaps are all 6 except one possible 12. Write the sites on the step-six integer lattice: with 9 sites one gets either nine consecutive indices or ten with one omitted. At least one index in each class mod 5 survives, so it cannot occur above 5. At eight sites the nine-index interval has a single residue with only one representative: index 4. Thus the unique extremizer has offsets 0,6,12,18,30,36,42,48. The exceptional prefix starting at 3 reaches three sites (3,5,7) but cannot add 11; the start at 5 fails at the third site. The exact extremizer occurs at A=97773421: trial division through sqrt(A+48) verifies that precisely those offsets are prime. The prime-run statement concerns the ordered integers, not only their classes mod 5.

## Two exact 33-templates and no start below 10^16

Combine the overlapping windows of the earlier one-defect proof with the common-residue longest-path observer. State is (last site, last half-gap, whether the budget was spent). Skip wheel survivors only by using the actual gap to the next named site. At each parent that covers a prime, try deleting a whole class before continuing. If no prime up to the number of parent sites is full, every subset is admissible. This justifies the upper bound and existence of admissible maxima. For the entire 33-site catalogue, repeat without pruning ties. There are 16 parents after key deduplication, 14 terminal, and exactly two reflected 33-site templates, each of span 210. The sole 12 lies at one end. Their exact forced roots modulo 19# are 8275193 and 1424287. Sieve through 199: 233857 candidates survive the first seven extra filters and seven survive all filters. The list below gives starting value, divisor, and marked offset. Thus starts below 10^16 can have at most 32 vertices in the residue-1 branch. For starts at or below 29, direct trial division through 1000 suffices: any forbidden length-34 (or length-33 for the height exclusion) prefix would end no later than 29+33·12. It also independently checks the low-start exceptions for residues 0 and 2. Attainment at 33 would follow from Dickson plus composite guards, since arbitrary insertion is not residue-monotone.

[["9887096516003633",283,128],["1494908063936213",229,108],["5059257716790203",239,210],["9317232996918773",223,194],["9364700023531717",223,36],["2142345380428117",223,54],["5359861762998607",239,130]]

The residue-2 ceiling is attained at 121327, with offsets 0,6,16,22,24,30,40. Direct consecutive-prime scan through 20 million gives lengths 7,13,7 in the three branches; the residue-one 13-site witness starts at 128939.

## Named boundary control

For each reflected 33-template, compute its even full-gap triangle, recording the leftmost even value at every depth, and fold a hypothetical incoming odd height using those controls in order. The two total charges are 80 and 170; both nevertheless send h=1 to 3. This is an explicit warning about treating length, dispersion, or total charge as a local certificate of preserving the Gilbreath wall. In contrast, the 14 *unmarked* 82-vertex extremizers all have output max(1,h−S), for charges S between 80 and 128; finite verification up to S+1 suffices, since beyond it there is never a reflection. The templates are not proved to be installed at the true wall at 2.

## Replays

```js
const main=()=>{

const P=9699690,A=new Uint8Array(P);for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
const prime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const ps=Array.from({length:500},(_,i)=>i).filter(p=>p>=23&&prime(p));
function dp(v,c,rec=false) {
const L=14,D=new Uint16Array(v.length*L),prev=rec?new Int32Array(v.length*L).fill(-1):null;
let best=1,end=-1;
for(let j=1;j<v.length;j++)for(let i=j-1;i>=0&&v[j]-v[i]<=12;i--){
 const d=(v[j]-v[i])/2,u=+(d===6);
 for(let b=u;b<=1;b++){const dest=j*L+7*b+d;let z=b===u?2:0,pred=-1;
 for(let h=1;h<=6;h++)if(Math.abs(d-h)%3===c){const k=i*L+7*(b-u)+h;if(D[k]&&D[k]+1>z){z=D[k]+1;pred=k;}}
 if(z>D[dest]){D[dest]=z;if(rec)prev[dest]=pred;}
 if(z>best){best=z;end=dest;}
 }}
if(!rec)return best;let w=[];if(end<0)return [best,[v[0]]];
while(end>=0){const x=v[Math.floor(end/L)];w.push(x);if(prev[end]<0)w.push(x-2*(end%7));end=prev[end];}
return [best,w.reverse()];
}
function* init(){for(let x=23;x<=P+1;x+=2)if(!A[x%P])yield x;}
function split(seq,put){let v=[],f=-1;for(const x of seq){let d=x-v.at(-1);if(d>12){if(v.length>=2)put(v);v=[];f=-1;}if(d===12){if(f>=0){if(v.length>=2)put(v);v=v.slice(f);}f=v.length;}v.push(x);}if(v.length>=2)put(v);}
const C=new Map();function norm(v){return v.map(x=>x-v[0]);}
split(init(),w=>{let v=norm(w);C.set(v.join(),v);});
const out=[];
for(let c=0;c<3;c++){
 const Q=[...C.values()].map(v=>[dp(v,c),v]).sort((a,b)=>a[0]-b[0]);let best=0,witness=[],seen=new Set(),top=19;
 while(Q.length){const [k,v]=Q.pop();if(k<=best)continue;const key=v.join();if(seen.has(key))continue;seen.add(key);if(v.length>=500)throw Error("extend prime list");const p=ps.find(p=>p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(!p){[best,witness]=dp(v,c,true);continue;}
 top=Math.max(top,p);
 for(let r=0;r<p;r++)split(v.filter(x=>x%p!==r),w=>{let z=norm(w),n=dp(z,c);if(n>best)Q.push([n,z]);});
 }
 out.push({c,best,witness,top,n:seen.size});
}
return out;
};
const results=main();
if(results.map(x=>x.best).join()!=="8,33,7")throw Error("ceiling");
```

```js
const catalog=()=>{

const P=9699690,A=new Uint8Array(P);for(const p of [2,3,5,7,11,13,17,19])for(let j=0;j<P;j+=p)A[j]=1;
const prime=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
const ps=Array.from({length:500},(_,i)=>i).filter(p=>p>=23&&prime(p));
function dp(v,c,rec=false) {
const L=14,D=new Uint16Array(v.length*L),prev=rec?new Int32Array(v.length*L).fill(-1):null;
let best=1,end=-1;
for(let j=1;j<v.length;j++)for(let i=j-1;i>=0&&v[j]-v[i]<=12;i--){
 const d=(v[j]-v[i])/2,u=+(d===6);
 for(let b=u;b<=1;b++){const dest=j*L+7*b+d;let z=b===u?2:0,pred=-1;
 for(let h=1;h<=6;h++)if(Math.abs(d-h)%3===c){const k=i*L+7*(b-u)+h;if(D[k]&&D[k]+1>z){z=D[k]+1;pred=k;}}
 if(z>D[dest]){D[dest]=z;if(rec)prev[dest]=pred;}
 if(z>best){best=z;end=dest;}
 }}
if(!rec)return best;let w=[];if(end<0)return [best,[v[0]]];
while(end>=0){const x=v[Math.floor(end/L)];w.push(x);if(prev[end]<0)w.push(x-2*(end%7));end=prev[end];}
return [best,w.reverse()];
}
function* init(){for(let x=23;x<=P+1;x+=2)if(!A[x%P])yield x;}
function split(seq,put){let v=[],f=-1;for(const x of seq){let d=x-v.at(-1);if(d>12){if(v.length>=2)put(v);v=[];f=-1;}if(d===12){if(f>=0){if(v.length>=2)put(v);v=v.slice(f);}f=v.length;}v.push(x);}if(v.length>=2)put(v);}
const C=new Map();function norm(v){return v.map(x=>x-v[0]);}
split(init(),w=>{let v=norm(w);C.set(v.join(),v);});

const can=[];
const c=1,k=33,Q=[...C.values()].filter(v=>dp(v,c)>=k),seen=new Set();
while(Q.length){const v=Q.pop(),key=v.join();if(seen.has(key))continue;seen.add(key);const p=ps.find(p=>p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(!p){can.push(v);continue;}
 for(let r=0;r<p;r++)split(v.filter(x=>x%p!==r),w=>{let z=norm(w);if(dp(z,c)>=k)Q.push(z);});
}
const outs=new Map();
function walk(v,path,h,b){if(path.length===k){let z=norm(path);outs.set(z.join(),z);return;}let i=path.at(-1);for(let x of v){if(x<=i)continue;if(x-i>12)break;if(v.at(-1)-x<2*(k-path.length-1))break;let d=(x-i)/2;if((h&&Math.abs(d-h)%3!==c)||(d===6&&b))continue;walk(v,[...path,x],d,b||d===6);}}
for(const v of can)for(const x of v)if(v.at(-1)-x>=2*(k-1))walk(v,[x],0,false);
return {n:seen.size,C:can.length,V:[...outs.values()]};
};
const {V,n,C}=catalog();
if(V.length!==2||n!==16||C!==14||V.some(w=>w.at(-1)!==210))throw Error("catalogue");
const sift=(V,L)=>{

const ps=[];for(let j=23;j<=199;j++)if(Array.from({length:Math.floor(Math.sqrt(j))-1},(_,i)=>i+2).every(p=>j%p))ps.push(j);
const M=9699690;let hits=[],count=0;
for(let w of V){let r=0,m=1;for(let p of [2,3,5,7,11,13,17,19]){const a=Array.from({length:p},(_,a)=>a).filter(a=>w.every(x=>(a+x)%p));if(a.length!==1)throw Error("CRT");while(r%p!==a[0])r+=m;m*=p;}if(m!==M)throw Error("mod");
let A=ps.map(p=>{let k=new Uint8Array(p),c=0;for(let t=0;t<p;t++)if(w.every(x=>(r+M*t+x)%p))k[t]=1,c++;return {p,k,c};}).sort((a,b)=>a.c/a.p-b.c/b.p);
let W=[0],P=1;const high=Number((L-BigInt(r)-1n)/BigInt(M));
for(let {p,k} of A.slice(0,7)){let X=[];for(let x of W)for(let j=0;j<p;j++){const t=x+P*j;if(t<=high&&k[t%p])X.push(t);}P*=p;W=X;}
for(let x of W)for(let t=x;t<=high;t+=P){count++;if(A.slice(7).every(({p,k})=>k[t%p]))hits.push(String(BigInt(r)+BigInt(M)*BigInt(t)));}
}
return {hits,count};

};
const test=sift(V,10n**16n);
if(test.count!==233857||test.hits.length!==7)throw Error("height sieve");
for(const str of test.hits){
 const s=BigInt(str),w=V[s%9699690n===8275193n?0:1];
 if(![223n,229n,239n,283n].some(p=>w.some(o=>(s+BigInt(o))%p===0n)))throw Error("unknown survivor");
}
const prime=x=>x>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(d=>x%d);
for(const [a,offsets] of [[97773421,[0,6,12,18,30,36,42,48]],[121327,[0,6,16,22,24,30,40]]]){
 const observed=Array.from({length:offsets.at(-1)+1},(_,i)=>i).filter(i=>prime(a+i));
 if(observed.join()!==offsets.join())throw Error("actual witness");
}
function smallPrefix(){
const p=Array.from({length:1001},(_,i)=>i).filter(x=>x>2&&prime(x));
for(let i=0;p[i]<=29;i++)for(let c=0;c<3;c++){
 let b=0,h=0,l=1;
 for(let j=i+1;j<p.length;j++){let d=p[j]-p[j-1];if(d>12||(d===12&&++b>1)||(h&&Math.abs(d/2-h)%3!==c))break;h=d/2;l++;}
 if(l>=[9,33,8][c])throw Error("small starting exception");
}
}
smallPrefix();
```
