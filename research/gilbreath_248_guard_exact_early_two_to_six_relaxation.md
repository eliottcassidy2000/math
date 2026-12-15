# Seventeen of eighteen early height-twos need not be exact

In the actual 248-gap guard at prime 191913031, all **seventeen** depth-172 sites with height 2 in the main plateau \([0,65]\) except offset **+63** may simultaneously be either 2 or 6. Here offsets are ending-prime ranks relative to the 248-gap anchor. This holds while all ordinary 0/4 switches remain free and every hot height may drop by four, with **+16=6 and +98=4** retained, as permitted by the [minus-four two-mark certificate](https://github.com/eliottcassidy2000/math/blob/b34fea810cf81574407f7d024a25be722c4969f7/research/weil_gilbreath_248_guard_joint_hot_drop_exact_two_marks.md). Thus the original stepped template does not require those seventeen non-0/4 heights to be exact.

If the eighteenth height may also rise, the exact failure predicate for the entire checked guard is
\[
 h_{63}=6,\qquad h_{64}=h_{65}=h_{66}=0.
\]
All simultaneously varied early rises, hot drops and other cold switches disappear from the verdict. A particularly short witness is the four-term input \((6,0,0,0)\), obtained by changing just +63 on the actual row. Its depth-three descendant at +66 is 6, so the depth-175 descent fails. This is a hypothetical mod-four-preserving change to a verified prime-derived row; it is not an alternative sequence of consecutive primes.

## Retire even that mark for one extra geometric cell

Instead of resetting at +66, keep cutoff **40** there (physical depth 212) and reset at +67; keep every other plateau unchanged. The [stepped-template price](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md) increases by just one positive-depth cell: the total descent variation stays 63, split into 23 and 40. The exact joint fold gives no bad prescribed cell for this revised **144-cell** template with all eighteen rises free. This leaves the two original named checks at +16 and +98, plus the supplied height alphabet and shallow baseline. The cutoff 40 is minimal at +66 under this wider model: there is a completion with height 6 there at relative depth 39, obtained by changing the following permitted sites:
\[
29,32,35,36,38,39,41,45,47,48,50,51,55,56,57,59,62,63 .
\]
Raising the cutoff only enough to skip the four-term obstruction need not suffice, because the same new height can obstruct a later cell on the descent. The revised cutoff is a claim about the guard template, not a count of raw-prime reads.

As a check on scope, all nominal height-2 sites in the main raised region are
\(6,7,12,13,14,15,29,36,38,39,45,47,55,56,57,59,62,63\).
The depth-172 entry at each of these sites is allowed to change by \(+4\), not arbitrarily. Outside the raised main region the originally supplied height-2 entries are held fixed; in particular allowing height 6 at a directly checked baseline site would of course break that check. Either fix +63 at its actual value in the old guard, or pay the extra cell in the revised template. This does not derive the wider envelopes from primes.

The [marked reset example](https://github.com/eliottcassidy2000/math/blob/cd504cf0916937946d54c60a4113a17377f2a162/research/gilbreath-248-edge-synchronization.md) suggested testing which height-2 marks are genuinely needed. The [late satellite extension](https://github.com/eliottcassidy2000/math/blob/4dd0e6f565f0a4cc51adb76466104dfec72d3a43/research/gilbreath_248_satellite_exact_guard_cost_without_height_mark.md) supplied the one-extra-cell trade: pay for a later descent instead of pinning one physical mark. The [fixed-endpoint collar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) guided keeping all shared switch inputs joint rather than multiplying independent parent ranges.

## Replay

The two branches of each switch are kept at the same address throughout both folds. The Boolean OR of bad guard outputs reduces to the four named sites in the original template, and to the constant zero in the revised template.

~~~js
const core = "const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}\nconst K=P.indexOf(191913031),lo=-70,hi=120;\nlet A=P.map((x,i)=>i?x-P[i-1]:0);\nfor(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);\nconst raw=A.slice(K+lo,K+hi+1),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();\nfunction mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}\nfunction op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}\nconst mt=new Map();\nfunction hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}\nconst cells=[];let row=raw.map((x,i)=>([16,98].includes(lo+i)?x:[0,4].includes(x)?mk(lo+i,x,4-x):[16,98].includes(lo+i)?x:x>4?mk(lo+i,x,x-4):x===2&&lo+i>=0&&lo+i<=65?mk(lo+i,x,6):x)), F=0,trace=[];\nconst G=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;\nfor(let d=0;d<=63;d++){\n for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){\n   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}\n }\n for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);\n}\nconst vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);\nconst V=[...vars].sort((a,b)=>a-b);\nfunction assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}\nconst singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));\n";
for(const extend of [false,true]){
 const source=extend?core.replace("j>=0&&j<=65?63:j>=96","j>=0&&j<=65?63:j===66?40:j>=96"):core;
 new Function("extend","console",source + "\nif(extend){if(F!==0)throw Error(\"extended guard fails\");}\nelse{\n if(String(V)!==\"63,64,65,66\")throw Error(V);\n for(let u=0;u<16;u++){\n  let a=F;while(a>max){const i=V.indexOf(U[a]);a=(u>>i&1)?R[a]:L[a];}\n  if(a!==+(u===1))throw Error(\"truth table \"+u);\n }\n const S=[29,32,35,36,38,39,41,45,47,48,50,51,55,56,57,59,62,63];\n let w=raw.slice(27-lo,66-lo+1);\n for(const j of S){const a=raw[j-lo];w[j-27]=a===2?6:a===0||a===4?4-a:a-4;}\n while(w.length>1)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));\n if(w[0]!==6)throw Error(\"depth-39 witness\");\n}\nconsole.log({extend,F,nodes:U.length});\n")(extend,console);
}
~~~


## Allowing every one of the eighteen twos to reach ten

Keep the same single downward step for hot heights and the +16 and +98 marks, but allow all eighteen early values to lie in \(\{2,6,10\}\). The exact new required cutoffs are \(B_{66}=40,B_{67}=18,B_{68}=20,B_{69}=15\). The rest of the original guard suffices on the checked strip through +120. Keep cutoff 40 at +66 and cutoff 20 at +67…+69. Every marked guard cell then passes. There are **147 guard cells**, four above the original 143: the total vertical variation is unchanged and each of these four positions must now have positive cutoff. This differs from [Hardy's actual residue-span coalescence](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md), which certifies the actual heights without supplying them in its particular prime fixture.

Do not automatically combine the two larger envelopes: up to eight downward on hot heights and even just the 2-to-6 rises can already break the 144-cell guard with +16 fixed. In that shared-input run the failing cells include +63 at relative depth 63. So the deeper hot-drop bound by itself does not justify the same guard for upward-moving height-twos.

~~~js
function run(T,up,extend){

const P=[];for(let x=191904001;x<=191919001;x+=2){let j=3;while(j*j<=x&&x%j)j+=2;if(j*j>x)P.push(x);}
const K=P.indexOf(191913031),lo=-64,hi=120;
let A=P.map((x,i)=>i?x-P[i-1]:0);
for(let t=2;t<=172;t++)for(let j=A.length-1;j>=t;j--)A[j]=Math.abs(A[j]-A[j-1]);
const raw=A.slice(K+lo,K+hi+1),H=Math.max(...raw),N=Array(H+1).fill(null),memo=new Map,um=new Map;
function mk(i,F){if(F.every(x=>x===F[0]))return F[0];const k=i+';'+F.join();if(um.has(k))return um.get(k);if(N.length>4500000)throw Error("limit");const z=N.length;N.push({i,F});um.set(k,z);return z;}
const alph=raw.map((h,i)=>[16,98].includes(i+lo)?[h]:h===2&&i+lo>=0&&i+lo<=65?Array.from({length:up+1},(_,t)=>2+4*t):h===0||h===4?[h,4-h]:h>4?Array.from({length:Math.min(T,Math.floor(h/4))+1},(_,i)=>h-4*i):[h]);
const pct=a=>N[a]?.i??Infinity;
function op(a,b,ty){if(a>b)[a,b]=[b,a];if(a===b)return ty?a:0;if(b<=H)return ty?a|b:b-a;const k=(a*5000000+b)*2+ty;if(memo.has(k))return memo.get(k);const i=Math.min(pct(a),pct(b)),res=mk(i,alph[i].map((_,j)=>op(pct(a)===i?N[a].F[j]:a,pct(b)===i?N[b].F[j]:b,ty)));memo.set(k,res);return res;}
const hm=new Map;function hot(a){if(a<=H)return +(a>4);if(!hm.has(a))hm.set(a,mk(pct(a),N[a].F.map(hot)));return hm.get(a);}
const G=j=>j>=0&&j<=65?63:extend&&j===66?40:extend&&j>=67&&j<=69?20:j>=96&&j<=97?3:j>=104&&j<=108?4:0;
const row=alph.map((F,i)=>mk(i,F)), trace=[],last={};let bad=0;
for(let d=0;d<=78;d++){
 for(let j=Math.max(66,lo+d+1);j<=hi;j++)if(hot(row[j-lo]))last[j]=d+1;for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
  const q=hot(row[j-lo]);if(q){bad=op(bad,q,1);trace.push([j,d]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],0);
}
const mm=new Map, LOC=x=>raw.flatMap((_,i)=>x>>BigInt(i)&1n?[i+lo]:[]);
function min(a){if(a<=H)return a?[0n]:[];if(mm.has(a))return mm.get(a);const {i,F}=N[a],z=1n<<BigInt(i);let all=F.flatMap((id,j)=>min(id).map(x=>j?x|z:x)),M=[];
 for(let x of all){if(M.some(y=>(x&y)===y))continue;M=M.filter(y=>(x&y)!==x);M.push(x);}mm.set(a,M);return M;
}
function restrict(a,x,y,cache){
 if(a<=H)return !!a;
 const v=cache.get(a);if(v!==undefined)return v;
 const {i,F}=N[a];
 const out=i+lo===16?restrict(F[alph[i].indexOf(x)],x,y,cache):
           i+lo===17?restrict(F[alph[i].indexOf(y)],x,y,cache):
           F.some(z=>restrict(z,x,y,cache));
 cache.set(a,out);return out;
}
return {nodes:N.length,last,trace,min:min(bad).map(LOC)};
}

const r=run(1,2,true);
if(r.trace.length||JSON.stringify(r.last)!=='{"66":40,"67":18,"68":20,"69":15,"96":2,"97":3,"104":2,"105":2,"106":4,"107":4,"108":4}')throw Error(r);
console.log(r);
~~~
