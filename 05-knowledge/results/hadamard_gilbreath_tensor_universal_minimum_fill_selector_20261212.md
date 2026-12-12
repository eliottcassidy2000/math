# A reusable binary selector for exact minimum triangle-fill counts

**Every positive integer N is the number of minimum fills of a chordless boundary in the ternary pure-tensor flag geometry.** The boundary has O(log N) flags, on O(log N) tensor axes. Its optimum is always one triangle per boundary flag. This is a construction for the Gilbreath comparison-board triangle model, **not a realization of tournament Hamiltonian path counts**. It realizes 7 and 21 too, so the two filling problems cannot already be identified by count alone.

A triangle varies a single coordinate. Mark a boundary flag and an axis through it. For a boundary whose minima saturate one per flag record (s,m): the counts of minimum fills containing, respectively not containing, that marked triangle. In particular a short port is a fill containing the marked triangle with that triangle removed; it leaves the two other seam flags and has one fewer triangle.

## The renewal algebra

Identify the marked axes of three arms with one common seam axis, identify their marked flags, and give the arms disjoint private axes. Take the XOR of the three boundaries, so the central flag survives. The resulting boundary stays chordless: each peripheral flag differs by at least two positions from the center and has a nonzero deviation on its own private axes. Peripheral flags of different arms therefore differ in at least two positions.

Suppose every arm has s_i>0. The exterior-boundary lower bound is the sum of the punctured boundary sizes; one extra triangle is sufficient and required by parity. The [shared-seam locality theorem](https://github.com/eliottcassidy2000/math/commit/0c2a1ca114f25227344a4e5b6c76b895f2035ed6) forces every minimum into the three arms and their seam. If the central triangle varies in the common axis, all three arms use short mode. Otherwise exactly one uses the full-mark mode without the seam triangle. Thus the new counts are

```
s = s1*s2*s3
m = m1*s2*s3 + s1*m2*s3 + s1*s2*m3.
```

This is literally multiplication of the marked packets s+epsilon*m with epsilon²=0. To make it a binary recursion, **move the mark** after gluing; do not keep reading the same dual-number coordinate.

## Three literal pieces and two physical moves

H, T, Z in the replay below are a hexagon of type (1,2), an octagon of type (1,1), and a unique-fill octagon of type (1,0). These are actual factor words. Their local marked counts are independently verified below by enumerating the chosen line at each boundary flag (all minima contain exactly one boundary flag per triangle). The octagons are representatives from the [four-factor classification](https://github.com/eliottcassidy2000/math/commit/a2d0d31273625e09345c29758eb92fb61fb0dd44).

We need a module with an **entrance** and a different **exit**, where the exit marked triangle occurs in precisely one entrance-full fill and in no entrance-short fill.

* Odd module D_o: glue T,T,Z. There are three minima. Move the entrance to peripheral flag 0022 of the first T, using axis 3 in that T (axes numbered from zero). Exactly the two fills using the first T's short mode contain the entrance triangle. The exit is the old central flag on the first T's full-mark axis 3. It occurs in the one remaining fill. Thus the entrance packet is (2,1), with the required exit.
* Even module D_e: glue H,T,Z. There are four minima. Move the entrance to flag 101 in H, on its axis 2 (the short-mode choice there). Exactly two fills use that triangle. Set the exit at H's flag 120, axis 0. It occurs in just one of the two remaining fills and neither of the short-mode fills. Thus the entrance packet is (2,2), also with the required exit.

Given a renewable boundary of total N and s=1, glue it with D_o and a fresh Z, or D_e and a fresh Z, at the entrance of the module. The induced totals are **2N+1** and **2N+2**, respectively. Move the mark to the module exit. A fill containing that exit has to choose the unique counted entrance-full mode of the module and the short modes of both other arms, so **s=1 again**. This is the physical joint selection step.

Start at Z for 1 and T for 2. For any larger target n, choose the odd or even move by parity and recurse on (n-1)/2 or (n-2)/2. Both terminal cases and every gluing preserve the exact topology, counts, and continuation mark. At every stage new private axes are fresh, and a boundary flag's exit triangle is never shared with the old arm's exterior. The bound on size follows since a move adds at most twelve axes and 28 flags. These are sparse boundary descriptions; the whole comparison board is larger. Examples: 7 uses 28 axes and 64 flags, 21 uses 38 axes and 88 flags, and 1,000,000,007 uses 328 axes and 768 flags.

When embedded as the top block at a tensor horizon, the [top-coefficient retraction](https://github.com/eliottcassidy2000/math/commit/318547e18feb09205f1be1b4d51f98f6244d9934) preserves these exact minima in the full comparison flag board. Counts here concern distinct flags and triangle sets, not repeated physical comparison slots or orderings of the triangles.

## Selector replay

```js
function tensor(s){
 let V=[1n];for(let j=0;j<s;j++){let n=1n<<BigInt(j);V=V.flatMap(v=>[v,v<<n,v^(v<<n)]);}
 return V;
}

function port(words){
 const s=words[0].length,w=words[0],idx=w=>BigInt(parseInt(w,3));
 const W=tensor(s),val=w=>W[parseInt([...w].reverse().join(""),3)];
 if(words.map(val).reduce((a,b)=>a^b,0n)||words.some((a,i)=>words.slice(0,i).some(b=>[...a].filter((v,j)=>v!==b[j]).length<2)))throw Error("not chordless");
 const E=words.map(w=>[...w].map((c,j)=>[..."012"].filter(v=>v!==c).reduce((a,v)=>a^1n<<idx(w.slice(0,j)+v+w.slice(j+1)),0n)));
 const axes=Array(s).fill(0);const F=[];function go(i,x,D){if(i===words.length){if(!x){axes[D[0]]++;F.push(D);}return;}
 for(let j=0;j<s;j++)go(i+1,x^E[i][j],[...D,j]);}
 go(0,0n,[]);return {axes,F};
}
const H={words:["010","101","120","002","211","222"],mark:"010",axis:0};
const T={words:["0000","0022","0110","0212","1001","1111","2021","2211"],mark:"0000",axis:2};
const Z={words:["0000","0110","0122","0202","1001","1111","2021","2211"],mark:"0000",axis:3};
function glue(ports){
 const n=1+ports.reduce((s,p)=>s+p.mark.length-1,0), mark="0".repeat(n), words=[mark], enc=[];
 let at=1;
 for(const p of ports){
  const map=[];for(let j=0;j<p.mark.length;j++)map[j]=j===p.axis?0:at++;
  const w=q=>{const z=[...mark];for(let j=0;j<q.length;j++)z[map[j]]=String((+q[j]-+p.mark[j]+3)%3);return z.join("");};
  enc.push({w,a:j=>map[j]});
  for(const q of p.words)if(q!==p.mark)words.push(w(q));
 }
 return {words,mark,enc};
}
function doubledOdd(){
 const g=glue([T,T,Z]), a=g.enc[0];
 return {port:{words:g.words,mark:a.w("0022"),axis:a.a(3)},exit:{word:g.mark,axis:a.a(3)}};
}
function doubledEven(){
 const g=glue([H,T,Z]), a=g.enc[0];
 return {port:{words:g.words,mark:a.w("101"),axis:a.a(2)},exit:{word:a.w("120"),axis:a.a(0)}};
}
function build(n){
 if(n===1n)return Z;if(n===2n)return T;if(n<1n)throw Error("positive target only");
 const odd=Boolean(n&1n),d=odd?doubledOdd():doubledEven();
 const g=glue([build((n-(odd?1n:2n))/2n),d.port,Z]),a=g.enc[1];
 return {words:g.words,mark:a.w(d.exit.word),axis:a.a(d.exit.axis)};
}

const check=(P,a)=>{if(port(P.words).axes.join()!==a)throw Error("seed");};
check(H,"1,1,1");check(T,"0,0,1,1");check(Z,"0,0,0,1");
for(const n of [1n,2n,3n,4n,7n,21n,127n,1000000007n]){
 const b=build(n);
 if(!b.words.includes(b.mark)||b.words.some((w,i)=>b.words.slice(0,i).some(v=>[...w].filter((x,j)=>x!==v[j]).length<2)))throw Error("geometry");
 console.log(String(n),b.mark.length,b.words.length);
}
```
