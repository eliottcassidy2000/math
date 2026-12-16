# Two-hot terminal handoff: exact adaptive parity prices

In the [cap-three, at most two hot contacts model](https://github.com/eliottcassidy2000/abstract-structures/blob/6ff499c022093dbb3349d41d1fb3b1f079f6cc89/concepts/guarded-computation/gilbreath-two-hot-wall-handoff-three-xor-reads.md), feedback changes the terminal test:

| Menu | Clean adaptive | Adaptive with one wrong report |
|---|---:|---:|
| Any pooled XOR | 2 | 5 |
| One contiguous interval XOR per report | 3 | 7 |

No report mask repeats along a path. These are universal worst-case prices. The 8-slot stencil, attainable by giving every odd tick a one-slot zero run, already supplies all 37 allowed weight-at-most-two inputs. Longer zero runs expand each selected run flag to its pooled parity. The reduction concerns the **terminal** wall, not keeping the wall at 1 all the way, and assumes the cap and sparsity.

## A short pooled strategy

Use the clean opening mask 16. On answer 0, accept exactly when mask 192 gives 0. On answer 1, accept exactly when mask 237 gives 1. These two branches are different and no single XOR decides the original problem.

For one-error correction, first read masks 192, 45, 208. The decoded three-bit integer rejects exactly 4, 5, 7. Those are a length-two path in the syndrome cube. Consequently for any observed syndrome at most two of its three coordinate flips reverse the verdict: every rejected vertex has a rejected neighbor, and a safe vertex cannot have all three rejected vertices as neighbors because the rejected vertices have mixed cube parity.

Let I be the sensitive coordinate set. With I empty, trust the verdict. With one sensitive coordinate, use two independent backup reports whose coordinate supports are that coordinate joined separately with each of the other two. With two sensitive coordinates, use their pair XOR and the full triple XOR. Both supports are fresh, and their intersection is exactly I. Reverse the provisional verdict iff both backup reports disagree with the first three. If the error is in a backup, at most one disagrees. If it is in the initial reads, both disagree exactly when the error was sensitive. This also gives a reusable pattern: a decision boundary with no all-sensitive vertex permits this last-two-reports repair of a three-bit linear summary.

## Exact lower bounds and interval witness

After an honest prefix, with two queries remaining, opposite verdicts each yield three possible suffixes (no lie, lie first, lie second) among four. Hence a four-report tree would truncate to a clean depth-two tree. Exhausting the 255 possible pooled masks gives exactly three eligible first reports: 16, 45, 61. The exact recursion below rejects all three at depth four. This is why the clean two-query strategy does not automatically give four robust reports.

The recursion represents the remaining tapes as bitsets U and W (zero or one error already spent). With one query left and U nonempty, its tapes can produce either answer. With two queries left, the same three-of-four argument requires U to have a single verdict. The search uses these necessary tests and tries every fresh mask; acceptance is possible iff the union has a single verdict or both children are solvable. It rules out depth six for intervals; the explicit tree below gives depth seven. Leaves are 1 for safe, 0 otherwise. Internal nodes are [mask, branch on 0, branch on 1].

## Replay (JavaScript)

```js
const A=Array.from({length:256},(_,i)=>i).filter(i=>pop(i)<=2);
function pop(i){let n=0;for(;i;i&=i-1)n++;return n}
function safe(i){let w=1;for(let j=0;j<8;j++)w=Math.abs(w-2*((1-j%2)+2*(i>>j&1)));return w===1}
const all=(1n<<BigInt(A.length))-1n,Q0=Array.from({length:255},(_,i)=>i+1),Y=A.reduce((t,a,i)=>t|(BigInt(safe(a))<<BigInt(i)),0n),F=all^Y,
P=Q0.map(q=>A.reduce((a,x,i)=>a|(BigInt(pop(x&q)&1)<<BigInt(i)),0n)),mono=u=>!(u&Y)||!(u&F);
const roots=Q0.filter((q,i)=>[P[i],all^P[i]].every(m=>P.some((p,j)=>j!==i&&mono(m&p)&&mono(m&(all^p)))));

function bounded(Q0,maxD,forceRoot){
const Y=A.reduce((t,a,i)=>t|(BigInt(safe(a))<<BigInt(i)),0n),all=(1n<<BigInt(A.length))-1n,N=all^Y,
P=Q0.map(q=>A.reduce((a,x,i)=>a|(BigInt(pop(x&q)&1)<<BigInt(i)),0n)),mono=u=>!(u&Y)||!(u&N);let calls=0;
function f(U,W,d,B){calls++;const T=U|W;if(mono(T))return Number(Boolean(T&Y));if(!d)return null;if(d<=2&&!mono(U))return null;if(d===1&&U)return null;
for(let j=0;j<Q0.length;j++){if(!B.length&&forceRoot&&!forceRoot.includes(Q0[j]))continue;if(B.includes(j))continue;const m=P[j],n=all^m,newB=[...B,j];
const a=f(U&n,(U&m)|(W&n),d-1,newB);if(a===null)continue;
const b=f(U&m,(U&n)|(W&m),d-1,newB);if(b===null)continue;
return [Q0[j],a,b];
}return null}
return {tree:f(all,0n,maxD,[]),calls};
}

const Qp=[192,45,208],par=x=>pop(x)%2,dec=b=>![4,5,7].includes(b);
function protocol(x,wrong){let n=0; const tap=q=>par(x&q)^(++n===wrong); let B=Qp.reduce((z,q,j)=>z+(tap(q)<<j),0);
 let I=0;for(let j=0;j<3;j++)if(dec(B)!==dec(B^(1<<j)))I|=1<<j;
 if(!I)return dec(B);
 let qs=[3,5,6,7].filter(m=>(m&I)===I);if(pop(I)===1)qs=qs.filter(m=>m!==7);
 const disagree=m=>tap(Qp.reduce((z,q,i)=>z^(m>>i&1?q:0),0))!==par(B&m);
 const p=disagree(qs[0]),q=disagree(qs[1]);return dec(B)!==(p&&q);}

const interval=[1,3,7,15,31,63,127,255,2,6,14,30,62,126,254,4,12,28,60,124,252,8,24,56,120,248,16,48,112,240,32,96,224,64,192,128];
const seven=[1,[16,[48,[63,[255,[240,1,[192,1,0]],[240,[224,1,0],0]],[255,[240,[192,1,0],0],[240,1,[192,1,0]]]],[240,[32,[31,[63,1,0],1],[224,0,[192,1,0]]],[32,[28,[192,1,0],[60,1,0]],[224,[192,1,0],1]]]],[15,[31,[3,[63,[255,1,0],[224,0,1]],[7,1,[14,1,0]]],[255,[254,1,[252,1,0]],[254,[252,1,0],0]]],[3,[31,[2,1,[12,0,1]],[63,1,[240,1,0]]],[30,[2,[12,0,1],0],[31,[2,1,0],[192,1,0]]]]]],[3,[7,[15,[31,[2,[192,1,0],1],[63,1,[255,1,0]]],[31,1,[63,1,[255,0,1]]]],[15,1,[31,1,[63,1,[255,0,1]]]]],[31,[7,1,[2,[63,1,[224,1,0]],[15,1,[6,1,0]]]],[127,[63,[62,[60,0,1],1],[64,[192,1,0],0]],[255,[192,[128,1,0],0],[254,1,[252,1,0]]]]]]];
function play(x,node,wrong){let h=0,seen=new Set();while(Array.isArray(node)){const q=node[0];if(seen.has(q)||!interval.includes(q))throw Error("invalid interval");seen.add(q);node=node[1+(par(x&q)^(++h===wrong))];}return Boolean(node);}
function clean2(menu){return menu.some(q=>[0,1].every(a=>{const B=A.filter(x=>par(x&q)===a);
 return menu.some(r=>r!==q&&[0,1].every(b=>new Set(B.filter(x=>par(x&r)===b).map(safe)).size<=1));}));}
if(String(roots)!=="16,45,61"||P.some(p=>p===Y||p===F)||bounded(Q0,4,roots).tree!==null)throw Error("pooled lower");
if(clean2(interval)||bounded(interval,6).tree!==null)throw Error("interval lower");
for(const x of A){
 if(play(x,[1,[16,[192,1,0],[252,1,0]],[3,1,[192,1,0]]],0)!==safe(x))throw Error("clean interval");
 for(let e=0;e<=7;e++)if(play(x,seven,e)!==safe(x))throw Error("interval witness");
 for(let e=0;e<=5;e++)if(protocol(x,e)!==safe(x))throw Error("pooled witness");
}
```

This sharpens the readout for the capped collar, not the arithmetic step needed to certify that collar on actual prime gaps.
