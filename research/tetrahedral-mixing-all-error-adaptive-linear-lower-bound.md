# The tetrahedral adaptive lower bound is 3e+3 for every e

The [earlier finite K4 computation](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md) suggested 3e+3 reads with e lies. Here the lower bound is proved for every e, and the matching upper bound is checked through e=14 (45 reads). The upper-bound strategy for arbitrary e remains open here.

## Three live candidates suffice

If three states have remaining lie budgets a,b,c≥0, any binary query has a majority answer on those three. The adversary always gives a majority answer while all three live; at most one budget is spent per query. If one is eliminated after u queries, the other two have budgets summing to at least a+b+c−u+1. Against two live candidates at remaining budgets x,y, at least x+y+1 further queries are necessary: each distinguishing answer can spend at most one unit, and until one budget goes negative both remain compatible. So the original triple required at least a+b+c+2 reads. If no one is eliminated the strategy has not succeeded. The argument also handles queries that do not split the candidates.

Identify the eight affine K4 cycle-space states with F₂³. Each edge is one of six distinct nonzero linear forms (after subtracting a known affine translate); choose the standard basis so the missing form is 111. For e≥1, consider a truthful prefix of two reads. If the two forms are independent, two candidates have full budget e and a third has budget e−1. If the forms repeat, at least four have full budget e. The triple bound and the first two counted reads give at least 3e+3. For e=0 dimension gives three. More generally in any dimension d≥2 with linear bit probes, a truthful prefix of d−1 queries gives rank either ≤d−2 (four full-budget states) or d−1 (two full-budget states and another one wrong), giving **3e+d** for e≥1. This is independent of the number of probes available and respects adaptivity because the adversary fixes the whole truthful prefix before choosing its three live candidates.

## Upper certificate through fourteen lies

The replay below searches the Markov state of eight residual budgets, using affine relabeling symmetries preserving the six allowed probes. It checks both child answers and allows repeated probes. The pruning uses the proved triple lower bound and the separate transcript-volume bound. The printed nonnegative root probe for every e≤14 certifies feasibility in 3e+3 queries. It is not evidence of a uniform strategy beyond the tested range.
```js

const F=Array.from({length:6},(_,i)=>i+1),par=q=>((q^(q>>1)^(q>>2))&1);
const P=[];for(let a=1;a<=7;a++)for(let b=1;b<=7;b++)for(let c=1;c<=7;c++){const f=Array.from({length:8},(_,x)=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));if(new Set(f).size!==8||!par(a)||!par(b)||!par(c))continue;for(let t=0;t<8;t++)P.push(f.map(x=>x^t));}
if(P.length!==192)throw Error(P.length);
const canon=v=>{let best=null,p0;for(const p of P){let z="";for(let i=0;i<8;i++){z+=String.fromCharCode(65+v[p[i]]+1);if(best!==null&&z>best.slice(0,z.length))break;}if(z.length===8&&(best===null||z<best)){best=z;p0=p;}}return [best,p0];};
const hist=Array.from({length:80},(_,n)=>{let s=1,a=[1],c=1;for(let i=1;i<=n;i++){c=c*(n-i+1)/i;s+=c;a.push(s)}return a});
function lower(v,t){const b=v.filter(x=>x>=0).sort((x,y)=>y-x);if(b.length<=1)return 0;if(b.length===2)return b[0]+b[1]+1;let s=b[0]+b[1]+b[2]+2;if(s>t)return s;if(b.reduce((u,z)=>u+hist[t][Math.min(z,t)],0)>2**t)return t+1;return s;}
const desc=(v,q,a)=>v.map((x,i)=>Math.max(-1,x-(par(q&i)^a)));
const M=new Map();
function f(v,t){if(v.filter(x=>x>=0).length<=1)return 0;if(lower(v,t)>t)return -1;const [k,p]=canon(v);const key=k+t;if(M.has(key)){const q=M.get(key);if(q<0)return -1;return F.find(z=>p.every((x,i)=>par(x&z)===(par(i&q)^par(p[0]&z))))||-1;}
 const scores=F.map(q=>{const a=desc(v,q,0),b=desc(v,q,1);return [q,a,b,Math.max(lower(a,t-1),lower(b,t-1))];}).sort((a,b)=>a[3]-b[3]);
 for(let [q,a,b,z] of scores){if(z>=t)break;if(f(a,t-1)>=0&&f(b,t-1)>=0){const c=F.find(z=>p.every((x,i)=>par(x&q)=== (par(i&z)^par(p[0]&q))));if(!c)throw Error("no sym");M.set(key,c);return q;}}
 M.set(key,-1);return -1;
}
for(let e=0;e<=14;e++){const v=Array(8).fill(e),q=f(v,3*e+3);console.log([e,q,M.size]);if(q<0)throw Error(e);}

```
