# The price of retaining five or six cap-eight prime runs

The [five- and six-run optima](https://github.com/eliottcassidy2000/math/blob/26f4ccebb8057cd6773321e54239b7cce13256f8/research/gilbreath-gap-eight-sharp-five-and-six-run-spacing.md) show that retaining the optimal quartet is expensive at the next join. Here the penalty persists at two more joins.

- If six starts retain a span-optimal five-run pattern, their minimum span is **43,220,858,400,300**, versus the unrestricted **10,930,473,934,800**. For the orientation published in the preceding note, the only best added rail is template 5 at offset **−40,387,895,978,010**, measured from the retained first start.
- If seven starts retain a span-optimal six-run pattern, their minimum span is **1,445,150,879,412,660**. The only best added rail in the published orientation is template 1 at offset **−1,434,220,405,477,860**. Both statements reflect with the templates. No optimum for unrestricted seven starts is asserted.

These lower bounds apply to actual consecutive runs that retain the indicated marked subpattern; equality here is a residue-wheel statement only. The known wheel witnesses do not prove any actual run of this length.

## Fixed-bank CRT rather than a first and last patch scan

For a fixed cluster J and extra template j, compute the residue union of J at each p. Then compute the set A_(j,p) of shifts for which inserting template j keeps at least one residue missing. Crucially this is formed from the full cluster union, not from neighboring pairs. The shift d has its forced congruence modulo 23#, relative to the chosen orientation's first start. Successively join A_(j,p) at p=29,31,37,41,43. Both searches use modulus **13,082,761,331,670,030**. In template order the numbers of remaining classes are
```
retained five: 1120 1400 1120 1120 1400 1120
retained six:  1680 2100 1680 1680 2100 1680
```
Check all representatives in [H−B,B], where H is old span and B the claimed new span. This interval follows directly from max(H,d)−min(0,d)≤B, so both exterior and every interior insertion are covered. Reject any separation below the [sharp pair bound](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md) and check the remaining primes up to 41 times the number of rails. For actual runs the earlier forced addresses exclude small primes, so residue coverage cannot be caused by one term equal to the divisor. For admissibility, larger primes cannot be filled.

Replay with T and X in the linked six-template ledger:
```js
const J5=[[3,0],[4,807447090870],[6,1112802521250],[1,1793725383450],[2,2832962422290]];
const J6=[[2,0],[3,749462884170],[1,1393367615640],[2,3582425306460],[6,8333743378380],[5,10930473934800]];
const mod=(x,m)=>(x%m+m)%m;
const primes=[];for(let p=2;p<=287;p++)if(primes.every(q=>p%q))primes.push(p);
function insert(J,B){
 const H=BigInt(J.at(-1)[1]),end=41*(J.length+1),ans=[],counts=[];
 for(let j=1;j<=6;j++){
  let m=223092870n;
  let C=[BigInt(mod(X[j-1]-X[J[0][0]-1],Number(m)))],Q=[];
  for(const p of primes.filter(p=>p>23&&p<=end)){
   const A=new Set(J.flatMap(([i,d])=>T[i-1].map(x=>(x+d)%p)));
   const R=Uint8Array.from({length:p},(_,d)=>{
    const U=new Set(A);for(const x of T[j-1])U.add((x+d)%p);
    return +(U.size<p);
   });
   if(p<=43){
    let N=[];for(const c of C)for(let v=0n;v<BigInt(p);v++){
     let d=c+m*v;if(R[Number(d%BigInt(p))])N.push(d);
    }
    C=N;m*=BigInt(p);
   }else Q.push([BigInt(p),R]);
  }
  counts.push(C.length);
  const a=H-B;
  for(const c of C)for(let d=a+mod(c-a,m);d<=B;d+=m){
   if(J.some(([,x])=>{const s=d-BigInt(x);return s<1784742960n&&s> -1784742960n;}))continue;
   if(Q.every(([p,R])=>R[Number(mod(d,p))]))ans.push([j,d.toString()]);
  }
 }
 return {counts,ans};
}
const a=insert(J5,43220858400300n),b=insert(J6,1445150879412660n);
if(JSON.stringify(a.ans)!=='[[5,"-40387895978010"]]'||
   JSON.stringify(b.ans)!=='[[1,"-1434220405477860"]]')throw Error("insert");
```

A reusable consequence: retaining a globally optimal small patch imposes a fiber of **joint** allowed shifts. It is unsafe to replace that fiber by a scalar span, even if the next patch has only one extra rail. Fixed-bank CRT makes the join exact but does not make the greedy choice optimal.
