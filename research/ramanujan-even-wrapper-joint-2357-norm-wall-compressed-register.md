# Exact joint 2,3,5,7 residue image of the even nested tournament selector

Use the even nested two-port wrapper (not the odd variable central-contact chart). For its ordinary Hamilton count H=F(1), ordered path-slot polynomial F(q)=sum_r(q)_r P_r satisfies U:F→q²F, V:F→q²F+q[F(q+1)-F(q-1)]. Even nonempty wrappers have F an even integer polynomial divisible by q². The [dyadic residue theorem](https://github.com/eliottcassidy2000/math/commit/79d620a7676c6f376cd2dbdd85fc436f4d2be7f1) realizes exactly 1 and 5 modulo 16 at every binary precision.

**Theorem.** For b>=4 and a,c,d>=1, the exact ordinary-H image modulo 2^b 3^a 5^c 7^d is
```
H≡1 or 5 (mod16),   3 does not divide H,
and if 5 divides H then H≡2 (mod3).
```
There is no other coupled restriction involving 7, including higher powers. All such residues occur at one common finite order, with at most O(b 2^b + 3^(a-1) 5^(c-1) 7^(d-1)) mate pairs (using the proved short-padded binary compiler; any improvement of that starting size carries over). These are modular images, not exact positive integer coverage.

## 1. The coupled norm wall
Modulo3, F(2)=F(-1)=H, F(0)=0, so blanks preserve H, each flag doubles it. Starting from the first pair H=1, no H divisible by 3 is attainable.

Modulo5 put (h,y)=(F(1),F(2)). Evenness and F(0)=0 give literal state maps
    U(h,y)=(h,-y),    V(h,y)=(h+y,3h+y).
Both invertible, starting at (1,4) after the first pair. The anisotropic norm h²+3y² over F5 is preserved by U and multiplied by 3 under V. Thus its quadratic character (interpreted +/-1) exactly equals H modulo3. It is a nonzero norm because -3=2 is nonsquare. If h=0, y≠0 and the norm 3y² is nonsquare, forcing H≡2 mod3. This forbids H≡10 mod15 despite separately attainable residues modulo3 and5.

Moreover V is multiplication by alpha=1+3 sqrt(2) on h+y sqrt(2) in F25, which has order24: alpha^6=3, alpha^8=2+3sqrt(2), alpha^12=-1, alpha^24=1. Thus this is a single 24-vector orbit, with ternary sign forced by the norm. For any (h, sign) except (0,+1), choose an output y' with that norm character and predecessor y≠0 under V: when h≠0 choose y'=0 for square, y'=2h for nonsquare; when h=0 choose y'=1. The forbidden predecessor condition would be y'=3h, avoided in each case. Long blanks can be chosen even, preserving the mod5 vector and all b binary digits before each flag. This already shows all permitted joint 3/5 low-state targets are selectable; LTE and CRT on blank exponent t modulo 3^(a-1) and 2*5^(c-1) lift arbitrary higher digits. This is separate from the extra order-three synchronization below.

## 2. Compressed low register for the 7 clock
The last exponent t has period 3 modulo7 because 4 has order3. It also has period3 modulo9. Thus treating their low clocks as independent is unjustified. Instead use a finite actual state register.

Modulo9 any nonempty F has F(3)=0 (q² factor). Put (h9,y9)=(F(1),F(2)). After t blank pairs and a flag it becomes
    (h9+4^t y9, 4^(t+1)y9-2h9).
Since y9≡h9 mod3, the two new entries agree MOD9:
    y9'-h9'=3(4^t y9-h9)≡0 (mod9).
Thus after just one macro, this clock reduces to **one** coordinate, H mod9, not the full value vector. It is independent of F(4).

For modulo7 let (u,v,w)=(F(1),F(2),F(3)). The blank has diagonal (1,4,2), and flag matrix
```
[ 1  1  0 ]
[-2  4  2 ]
[ 0 -3  5 ]
```
of determinant 36≡1 mod7. Both invertible, so the vector stays nonzero beginning at (1,4,2). At mod5 the preceding norm and nonzero state remain exact. All three finite macro transitions depend only on t mod6. For any t residue mod6 we can choose t>=ceil(b/2) to preserve H mod2^b before and after the flag.

After the first macro, admissible finite states consist of
- H mod9 a unit (six choices), y9=h9;
- nonzero vector (h5,y5) with norm character forced by the ternary sign (twelve choices for each sign);
- nonzero vector (u,v,w) mod7 (342 choices).
Total 6*12*342=24,624 stable states. There is one initial transient q² with y9=4, h9=1.

**Exact finite control certificate.** Starting at q², form all six macro transitions from each reachable state. There are exactly 24,625 states including that transient, and all 24,624 admissible stable states lie in one strongly connected component. From the first stable state as a hub, forward BFS reaches every stable state within 12 transitions; reversed BFS reaches every stable state (and the initial transient) within 12. This both exhausts the admissible set and proves bounded routing from any literal wrapper after its first macro. Among the stable states with y5 and v7 nonzero, read the outgoing H values at mod9,5,7 for each of the six macro labels. They cover exactly 189 targets:
    h9 unit, h5 in F5, h7 in F7, excluding h5=0,h9≡1 mod3.
There are 210 candidate low triples before removing those 21 forbidden ones. The nonzero precursor condition makes F(2) a unit at all three odd primes when the final macro is chosen. This certificate compresses away the unused fourth q-evaluation mod9; no higher p-adic sample is assumed in the routing.

## 3. Lift to every power with one final actual flag

First obtain the target binary residue from the dyadic theorem. Append one long blank–flag to enter the stable bank, then follow the route from its current register to a predecessor for the desired final low triple (mod9,5,7), choosing every blank length >=ceil(b/2) in its prescribed class mod6. The final predecessor actually has H and Y=F(2) with Y a unit modulo3,5,7.

For the target R the final macro has H_new=H+4^t Y. LTE gives the exact orders of 4 modulo the three powers:
    3^(a-1),  2*5^(c-1),  3*7^(d-1).
The reduction of (R-H)/Y is 1 mod3, ±1 mod5, and one of <4> mod7, as certified by the selected low transition. Those cyclic subgroups contain *all* lifts of those low residues at their respective powers: v3(4-1)=1, v5(4²-1)=1, v7(4³-1)=1. Thus solve for t modulo each order. The 5 period is coprime to the others; the only common factor between 3 and 7 periods is 3 (when a>=2). It is already compatible because the chosen low transition fixes t mod3 simultaneously modulo9 and modulo7. CRT gives one exponent modulo 2*3^(a-1)*5^(c-1)*7^(d-1), with the correct class mod6, and choose the representative >=ceil(b/2). This sets every higher digit while preserving the binary residue. For a=1 first extend the target choose any compatible lift to mod9, apply the result with a=2, then reduce. Every finished board can be padded by unflagged outer pairs to a common size, since those do not change H.

This proves exact sufficiency, and the binary/ternary/norm invariants give necessity. The compressed certificate is also a principled way to approach an 11 clock, whose period shares a mod25 address, but no such extension is asserted here.

## 4. Reproducible finite certificate and literal evaluation replay

The JS routine generates the exact state graph, checks all final low targets, and permits forward/reverse BFS from a stable hub. (Index 0 is transient, index 1 stable.) The second routine evaluates the actual polynomial function arrays at each modulus, routes through the verified bank, tests every final exponent progression, and checks the joint target image. No interpolation or floating arithmetic is needed at these sizes.

```js
function joint7(){let mod=(x,m)=>((x%m)+m)%m,pow=(x,t,m)=>{let v=1;while(t--)v=v*x%m;return v};
function step(s,t){let [h,y,u,v,a,b,c]=s;let H=4**(t%3)%9*y%9,U=pow(4,t,5)*v%5,B=pow(4,t,7)*b%7,C=pow(2,t,7)*c%7;
 return [mod(h+H,9),mod(4*H-2*h,9),mod(u+U,5),mod(3*u+U,5),mod(a+B,7),mod(-2*a+4*B+2*C,7),mod(-3*B+5*C,7)]}
let init=[1,4,1,4,1,4,2],seen=new Map([[init.join(','),0]]),states=[init],arcs=[],depth=[0];for(let i=0;i<states.length;i++){let a=[];for(let t=0;t<6;t++){let s=step(states[i],t),key=s.join(',');if(!seen.has(key)){seen.set(key,states.length);states.push(s);depth.push(depth[i]+1)}a.push(seen.get(key))}arcs.push(a)}
let cols=new Map();for(let i=0;i<states.length;i++)for(let t=0;t<6;t++){let x=states[i],y=states[arcs[i][t]];if(x[1]%3&&x[3]&&x[5]){let k=[y[0],y[2],y[4]].join(',');cols.set(k,{i,t})}}
let back=Array.from({length:states.length},()=>[]);for(let i=0;i<arcs.length;i++)for(let j of arcs[i])back[j].push(i);let rev=new Set([0]),queue=[0];for(let i=0;i<queue.length;i++)for(let j of back[queue[i]])if(!rev.has(j)){rev.add(j);queue.push(j)}
let goal=[];for(let h=0;h<9;h++)if(h%3)for(let u=0;u<5;u++)if(u||h%3===2)for(let a=0;a<7;a++)if(!cols.has([h,u,a].join(',')))goal.push([h,u,a]);
return {size:states.length,reverse:rev.size,maxDepth:Math.max(...depth),target:cols.size,missing:goal,states,arcs}
}
// let g=joint7(); assert g.size===24625 && g.target===189 && !g.missing.length.
// From index1 on g.arcs and its reversal, BFS distances check size 24624/24625 and max depth12.
```

```js
function lift7audit(g,b,a,c,d){let mods=[2**b,3**a,5**c,7**d],pad=Math.ceil(b/2),period=2*3**(a-1)*5**(c-1)*7**(d-1);
const mod=(x,m)=>((x%m)+m)%m;function pow(x,t,m){let a=1;while(t){if(t&1)a=a*x%m;x=x*x%m;t>>=1}return a}
const U=(f,t)=>f.map((x,i)=>x.map((v,q)=>v*pow(q,2*t,mods[i])%mods[i])),V=f=>f.map((x,i)=>x.map((v,q)=>mod(q*q*v+q*(x[(q+1)%mods[i]]-x[(q+mods[i]-1)%mods[i]]),mods[i]))), macro=(f,t)=>V(U(f,pad+mod(t-pad,6)));
const state=f=>[f[1][1]%9,f[1][2]%9,f[2][1]%5,f[2][2]%5,f[3][1]%7,f[3][2]%7,f[3][3]%7];
let ids=new Map(g.states.map((x,i)=>[x.join(','),i])),back=Array.from({length:g.size},()=>[]);for(let i=0;i<g.size;i++)for(let t=0;t<6;t++)back[g.arcs[i][t]].push([i,t]);
let rev=Array(g.size).fill(null),queue=[1];rev[1]=[-1,-1];for(let i=0;i<queue.length;i++)for(let [j,t] of back[queue[i]])if(!rev[j]){rev[j]=[queue[i],t];queue.push(j)}
let fw=Array(g.size).fill(null);queue=[1];fw[1]=[-1,-1];for(let i=0;i<queue.length;i++)for(let t=0;t<6;t++){let j=g.arcs[queue[i]][t];if(!fw[j]){fw[j]=[queue[i],t];queue.push(j)}}
let targets=new Map;for(let i=1;i<g.size;i++)if(g.states[i][3]&&g.states[i][5])for(let t=0;t<6;t++){let j=g.arcs[i][t],x=g.states[j];targets.set([x[0],x[2],x[4]].join(','),[i,t])}
let seen=new Set(),L0=2*Math.ceil(b/4),L=4*Math.ceil((Math.ceil(b/2)+2)/4)-2,starts=0,maxRoute=0;
for(let word of [[0],[0,1,0]]){let f=mods.map(m=>Array(m).fill(1));for(let flag of word)f=flag?V(f):U(f,1);f=U(f,L0);for(let j=0;j<mods[0]/16;j++){
 let root=macro(f,0),id=ids.get(state(root).join(',')),count=1;while(id!==1){let [next,t]=rev[id];root=macro(root,t);id=next;count++}if(state(root).join(',')!==g.states[1].join(','))throw Error('hub');starts++;
 for(let [target,[pre,t0]] of targets){let route=[],i=pre;while(i!==1){let [p,t]=fw[i];route.push(t);i=p}let aroot=root;for(let t of route.reverse())aroot=macro(aroot,t);if(state(aroot).join(',')!==g.states[pre].join(','))throw Error('pre');maxRoute=Math.max(maxRoute,count+route.length+1);
 let lo=pad+mod(t0-pad,6);for(let t=lo;t<lo+period;t+=6){let H=mods.map((m,i)=>mod(aroot[i][1]+pow(4,t,m)*aroot[i][2],m));if(H[0]!==f[0][1]||[H[1]%9,H[2]%5,H[3]%7].join(',')!==target)throw Error('target');seen.add(H.join(','))}
 }f=U(V(V(f)),L)
}}
let expect=mods[0]/8*9*3**(a-1)*5**(c-1)*7**d;if(seen.size!==expect)throw Error('missing '+seen.size+' expected '+expect);return {b,a,c,d,starts,targets:seen.size,maxRoute,period}
}
```

- exponents (b,a,c,d)=(4,2,1,1): 378 distinct allowed residues, route length <=21, final period 6.
- exponents (b,a,c,d)=(4,2,2,2): 13230 distinct allowed residues, route length <=21, final period 210.
- exponents (b,a,c,d)=(5,3,2,2): 79380 distinct allowed residues, route length <=24, final period 630.

Earlier standalone 3/5 replay (12 products with b=4..6,a,c=1..2) checked 3024 targets. The three 3/5/7 replay sizes sum to 92988 allowed targets. The p-adic proof is the final-exponent CRT, not extrapolation of these tests.

## Archive lenses
- [Odd wrapping dyadic–ternary parity lock](https://github.com/eliottcassidy2000/math/blob/31aafba64b4b1e915b016eb2e0e00e99d21079f9/research/chan-pak-odd-wrapper-dyadic-ternary-parity-lock.md): coupling between individually permitted residues can persist at all precisions, but from a different mechanism and family.
- [Ordinary Chan–Pak joint dyadic–ternary coverage](https://github.com/eliottcassidy2000/math/blob/31aafba64b4b1e915b016eb2e0e00e99d21079f9/research/gauss-chan-pak-joint-dyadic-ternary-coverage.md): a different non-self-converse mechanism permits other binary and ternary residues; current norm wall should not be exported to unrestricted counts.
- [Short dyadic wrapper lifting](https://github.com/eliottcassidy2000/math/commit/79d620a7676c6f376cd2dbdd85fc436f4d2be7f1) supplies the binary starting word, and the [mixed-radix circuit](https://github.com/eliottcassidy2000/math/commit/719c1252cd274492f40dc24a6aba4bfc7402cac0) illustrates why separate prime marginals miss a shared relation.
- [Collatz joint dyadic–ternary height fence](https://github.com/eliottcassidy2000/math/blob/31aafba64b4b1e915b016eb2e0e00e99d21079f9/research/collatz-0110-joint-dyadic-ternary-1440-density-fence.md) uses CRT on the actual marked addresses, with a different physical process. Neither modular theorem proves universal Collatz or Chan–Pak.