# Directed first arrivals recover the ten square-sum closures

On the [actual marked Q25 switch](https://github.com/eliottcassidy2000/math/blob/def3e9696a19482232d44317be6ef253cfa1a8e7/research/hardy-square-sum-25-marked-clock-node-to-edge-switch.md), the entire labelled diagonal resolvent is identical for all ten closures. First arrivals from 18 at targets {2,13} distinguish all ten; one target does not. With one erroneous report the unique minimum fixed bank is {2,13,22,23}. Four adaptive reads reach the earliest possible deadline, two steps earlier than the four-target fixed bank.

## The invisible diagonal and the visible transfer

Enumerate spanning paths of Q25 from its leaf 18, close each at 18 with a marked arc, and apply the original Euler switch at 25 between its compulsory neighbors 11 and 24. The ten paths have distinct final endpoints 2,3,4,8,9,10,11,13,22,23. The switch has loop weight t, bypass weight −t, and ordinary switch weights sqrt(1−t²), with |t|<1. The common determinant is D(X)=1−tX+tX²⁴−X²⁵. Deleting any state other than 25 destroys both directed cycles containing the marked return, leaving just the tap loop and diagonal cofactor 1−tX. Deleting 25 leaves the bypass cycle and cofactor 1+tX²⁴. Neither depends on the closure. This moves the actual backbone, unlike the [prior two-tap ambiguity](https://github.com/eliottcassidy2000/math/blob/2d941a12d8b6053c09564b89e70d3bedc27f3f2a/research/henriksson-square-sum-two-tap-directed-routing-blindness.md).

With t≠0, the unique shortest route from 18 to any target strictly beyond 25 uses the bypass, saving one step from the path position. All other first arrivals are precisely the path position, including every target when t=0. The first coefficient never vanishes since the shortest route is unique and contains only nonzero factors. Direct integer numerator iteration confirmed all 750 predicted read times for t=−3/5,0,3/5.

The old {2,3,11} anchors distinguish only nine signatures. Closures 13 and 22 both report (21,18,6) off zero and (22,19,6) at zero. This is a distinct problem from the first-twelve forest integration. The within-bracket double 22 of anchor 11 is indispensable in the minimum noisy-routed bank, while 11 still supplies the compulsory physical contact.

## Fixed and adaptive budgets

All reads in a run are at distinct targets, and unarrived targets are reported as one common symbol at the deadline. The regime t=0 or t≠0 is known.

| Read model | Nonzero t | t=0 |
| --- | ---: | ---: |
| Earliest no-error deadline, any fixed bank | 19 | 20 |
| Earliest no-error deadline, two fixed targets | 20 | 20 |
| Earliest one-error deadline, any fixed bank | 20 | 21 |
| Earliest one-error deadline, four fixed targets | 22 | 23 |
| Earliest one-error deadline, four adaptive reads | 20 | 21 |

A fixed bank correcting one error must have Hamming distance three. Closures 13/22 differ only at {13,14,22,23}, and closures 3/23 only at {2,3,22,23}. A four-target bank must include {22,23} and one member from each residual pair. Closures 2/11 agree at 22 and among those candidates differ only at 23, 13 and 2. This forces the unique bank and rules out a fixed three-target bank.

Three adaptive reads would require the first read to be injective: if a pair agrees there, follow one closure's truthful first and second replies. The other closure is still possible with at most one error used. Its truthful last answer cannot be distinguished from one lie on the first closure's last read. But no single target is injective. The recursion below exhibits four-read strategies at the earliest deadlines, starting at target 1. No adaptive strategy can beat those deadlines: the two full read rows for 13/22 differ in just two positions one step earlier. A transcript midway between them is consistent with either closure and one error, including along an adaptive interrogation that does not revisit a target.

Without errors, {3,13,23} works by time 19 off zero; at zero, {3,13} is the only two-target bank by time 20. With one error, {3,11,13,22,23} achieves the earliest possible deadline in both regimes. This is the finite observability distinction of the [archived 101-clock joint-port theorem](https://github.com/eliottcassidy2000/math/blob/2d941a12d8b6053c09564b89e70d3bedc27f3f2a/05-knowledge/results/clock101_joint_ports_20261029/README.md): naming every state is not the same as reading its transfers. It is not a claim about GRH.

## Exact replay

```js
const V=Array.from({length:25},(_,i)=>i+1), G=V.map(u=>V.filter(v=>u!==v&&Number.isInteger(Math.sqrt(u+v))));
const Q=[];function dfs(p,m){if(p.length===25){Q.push(p);return;}for(const v of G[p.at(-1)-1])if(!(m&(1<<(v-1))))dfs([...p,v],m|(1<<(v-1)));}dfs([18],1<<17);Q.sort((a,b)=>a.at(-1)-b.at(-1));
const W=(b,H,root=18)=>Q.map(p=>V.map(v=>{const i=p.indexOf(root),j=p.indexOf(v),s=p.indexOf(25),d=(j-i+25)%25;return Math.min(H+1,d-(b&&((s-i+25)%25)<d&&s!==i&&j!==s));}));
const has2=m=>!!(m&(m-1));
function fixed(b,H,d,k,root=18){const w=W(b,H,root),bad=[];for(let i=0;i<10;i++)for(let j=0;j<i;j++)bad.push(w[i].reduce((a,t,q)=>a|((t!==w[j][q])<<q),0));const out=[];
function f(q,B,n){if(!n){if(bad.every(m=>{let x=m&B;for(let r=1;r<d;r++)x&=x-1;return x;}))out.push(V.filter(v=>B&(1<<(v-1))));return;}for(let i=q;i<=25-n;i++)f(i+1,B|(1<<i),n-1);} f(0,0,k);return out;}
function adaptive(b,H,steps,clean=(1<<10)-1,spent=0){const w=W(b,H),P=V.map((v,j)=>[...new Set(w.map(r=>r[j]))].map(t=>w.reduce((m,r,i)=>m|((r[j]===t)<<i),0)).concat(0));const seen=new Map();
function f(a,c,used,k){if(!has2(a|c))return -2;if(!k||k===1&&a)return -1;const key=[a,c,used,k].join("/");if(seen.has(key))return seen.get(key);
for(let j=0;j<25;j++){if(used&(1<<j))continue;let good=true;for(const m of P[j]){const na=a&m,nc=(c&m)|(a&~m);if(f(na,nc,used|(1<<j),k-1)===-1){good=false;break;}}if(good){seen.set(key,j+1);return j+1;}}
seen.set(key,-1);return -1;}return f(clean,spent,0,steps);}

const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!same(Q.map(p=>p.at(-1)),[2,3,4,8,9,10,11,13,22,23]))throw Error("paths");
for(const b of [true,false]){
 const h=b?20:21,w=W(b,24);
 if(!fixed(b,24,1,2).some(x=>same(x,[2,13])) || fixed(b,24,1,1).length)throw Error("two reads");
 if(new Set(w.map(r=>[r[1],r[2],r[10]].join())).size!==9 || !same([1,2,10].map(i=>w[7][i]),[1,2,10].map(i=>w[8][i])))throw Error("anchors");
 if(fixed(b,h-2,1,25).length || !fixed(b,h-1,1,3).length || (b?fixed(b,19,1,2).length!==0:!same(fixed(b,20,1,2),[[3,13]])) || !fixed(b,20,1,2).length)throw Error("no-error deadlines");
 if(fixed(b,h-1,3,25).length || !fixed(b,h,3,5).some(x=>same(x,[3,11,13,22,23])) || fixed(b,h+1,3,4).length || !same(fixed(b,h+2,3,4),[[2,13,22,23]]))throw Error("fixed bank");
 if(adaptive(b,h-1,4)!==-1 || adaptive(b,h,4)!==1 || adaptive(b,24,3)!==-1)throw Error("feedback");
}
for(const t of [-3,0,3])for(const p of Q){
 const a=t?4:5,s=p.indexOf(25),pred=p[s-1],succ=p[s+1];
 let v=V.map(x=>BigInt(x===18)),first=V.map(()=>null);
 for(let n=0;n<=24;n++){
  for(let i=0;i<25;i++)if(v[i]&&first[i]===null)first[i]=n;
  let u=V.map(()=>0n);
  for(let i=0;i<25;i++){const x=p[i],w=v[x-1];
   if(x===pred){u[24]+=BigInt(a)*w;u[succ-1]-=BigInt(t)*w;}
   else if(x===25){u[24]+=BigInt(t)*w;u[succ-1]+=BigInt(a)*w;}
   else u[p[(i+1)%25]-1]+=5n*w;
  }
  v=u;
 }
 if(!same(first,V.map(x=>p.indexOf(x)-(t!==0&&p.indexOf(x)>s))))throw Error("iteration");
}
```
