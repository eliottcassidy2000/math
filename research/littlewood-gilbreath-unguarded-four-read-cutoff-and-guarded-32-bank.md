# The unguarded four-read cutoff is 25; two guard exclusions get to 32

This extends the [four distinct unguarded reads through 24](https://github.com/eliottcassidy2000/math/blob/fa11824987ff1c8d733c4b0e77c3173deefc1330/research/heraclitus-gilbreath-distinct-four-addresses-through-24-and-fault-ceiling.md) and the [three-read impossibility from nine bits](https://github.com/eliottcassidy2000/math/blob/08526b7dec30c8283387445bbba68875aae7f08d/research/littlewood-gilbreath-mask-width-eight-sixteen-three-read-break.md). The model is k bits and addresses 0,…,4k−1 with factor max(1,s+1−4j) at site j. All claims here about four reads concern fixed banks and one adversarially wrong symbol.

* **Twenty-five bits:** the four last addresses, fully unguarded, have distance at least three over the integers, hence also with a no-wrap modulus. Every pair separates all masks.
* **Twenty-six and above:** four unguarded reads cannot work over *any* moduli, even with exact integer output.
* **Thirty-two bits:** four distinct addresses work when two named sites are guarded out, one each on two rows. The bank is addresses 124,125,126,127, with zero-based forward site 18 omitted only at address 125 and site 0 omitted only at address 127. The previous three-read obstruction makes four optimal here even relative to feedback.

## The fixed unguarded obstruction

Only the last three addresses see the last site. Distance three for a difference at just that site therefore forces a fixed distinct-address bank to contain all three. If repeated unguarded addresses are allowed, any repeated pair already fails to separate at k≥9 by the integer one-row collisions, even at different moduli; so no such bank escapes by repeating. Now read sites in reverse order, starting at index 0. The outer full-address pair uses factors 4j+2 and 4j+4. The two subsets
```
{4,6,7,17,25} and {3,8,12,13,19}
```
give on that pair respectively the identical outputs (100245600,134184960). Both subsets exist from width 26 on and the factor formulas are independent of width in reverse order. Hence that forced pair can never separate; distance three is impossible. This obstruction is for fully unguarded reads, not an impossibility at width 26 or 32 with guards or with feedback.

## A compact exact proof of the winning banks

For each pair of rows take valuations at all primes ≤4k, making a rectangular integer matrix on the k bits. Two product profiles coincide precisely if some nonzero signed difference in {-1,0,1}^k is in its kernel. Reduce the matrix modulo 251, row-reduce, and enumerate ternary assignments to the free coordinates only. Every possible integer collision appears in that modular candidate list; explicitly test the original integer equations on those candidates. This avoids enumerating 2^32 inputs. A common no-wrap modulus, for example (4k)^k+1, suffices for the winning banks; no minimization of their moduli is claimed.

```js
const P=251;
function test(n,bank){
  const ps=[];
  for(let p=2;p<=4*n;p++)if(!ps.some(q=>p%q===0))ps.push(p);
  const rows=([s,skip])=>ps.map(p=>Array.from({length:n},(_,j)=>{
    if(skip.includes(j))return 0;
    let v=0,a=Math.max(1,s+1-4*j);
    while(a%p===0){a/=p;v++;}
    return v;
  }));
  function pair(A,B){
    const M=[...A,...B],V=M.map(r=>r.slice()),pivot=[];let r=0;
    for(let j=0;j<n;j++){
      const i=V.findIndex((a,i)=>i>=r&&a[j]);if(i<0)continue;
      [V[i],V[r]]=[V[r],V[i]];
      let m=1;while(m*V[r][j]%P!==1)m++;
      V[r]=V[r].map(x=>x*m%P);
      for(let k=0;k<V.length;k++)if(k!==r&&V[k][j]){
        const w=V[k][j];V[k]=V[k].map((x,l)=>(x+P*P-w*V[r][l])%P);
      }
      pivot.push(j);r++;
    }
    const free=Array.from({length:n},(_,i)=>i).filter(j=>!pivot.includes(j));
    for(let t=1;t<3**free.length;t++){
      let x=t,d=new Int8Array(n);
      for(const j of free){d[j]=[0,1,-1][x%3];x=Math.floor(x/3);}
      let ok=true;
      for(let i=0;i<pivot.length;i++){
        const v=((P*P-V[i].reduce((s,w,j)=>s+w*d[j],0))%P+P)%P;
        if(v!==0&&v!==1&&v!==P-1){ok=false;break;}
        d[pivot[i]]=v===P-1?-1:v;
      }
      if(ok&&M.every(w=>w.reduce((s,v,j)=>s+v*d[j],0)===0))
        throw Error("integer collision "+d);
    }
    return free.length;
  }
  const R=bank.map(rows),nullities=[];
  for(let i=0;i<R.length;i++)for(let j=0;j<i;j++)nullities.push(pair(R[i],R[j]));
  return nullities;
}
console.log(test(25,[[96,[]],[97,[]],[98,[]],[99,[]]]));
console.log(test(32,[[124,[]],[125,[18]],[126,[]],[127,[0]]]));
```

These are abstract prepared-mask codes; they do not certify occurrence of a prime mask or cooling of a real Gilbreath wall.
