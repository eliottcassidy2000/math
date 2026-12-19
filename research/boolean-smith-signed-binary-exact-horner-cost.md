# Exact signed-digit cost for Boolean row-load-three Smith presentations

The [two-copy sparse Horner compiler](https://github.com/eliottcassidy2000/math/blob/bd7aed5b27b3148f4d0d9d47726563186e684ec9/research/littlewood-row-load-three-logarithmic-cyclic-smith.md) extends to signed digits \(0,\pm1\) without increasing row load. For a signed binary expansion of the positive order \(s>1\), with leading 1, \(k\) trailing digits, and \(w\) nonzero trailing digits, the order of the resulting square Boolean matrix is
\[
 2+2k+w .
\]
Its cokernel is exactly \(\mathbb Z/s\), and every row contains at most three ones. The minimum over **all signed expansions in this architecture** is computed by an exact linear-size dynamic program, rather than using ordinary binary or minimizing the digit count alone.

## Signed digits are still Boolean relations

Keep permanent \(t,n=-t\) and two marked copies \(x,y\) of \(\epsilon m t\), where \(m\) is the current prefix value and \(\epsilon=\pm1\) is its state sign. The leading prefix uses \(x=t\) and one copy \(y=t'\), with relations \(t+n=t'+n=0\).

For a zero digit use \(X+x+y=Y+x+y=0\); this doubles the magnitude and flips \(\epsilon\). For a signed unit digit \(\delta\), first create \(u+x+y=0\). Choose \(c\) to be the permanent variable with value \(-\epsilon\delta t\). Now impose \(X+u+c=Y+u+c=0\). The new copies both represent \(\epsilon(2m+\delta)t\), so no written coefficient changes sign. At the last digit omit \(Y\) and its defining relation, and impose \(X=0\). All auxiliary relations eliminate by unit pivots in chronological order, leaving exactly \(\pm s\,t=0\).

## Optimize length and nonzeros together

Let \(C(1)=0\). For even \(s\), \(C(s)=2+C(s/2)\). For odd \(s>1\),
\[
 C(s)=3+\min\{C((s-1)/2),C((s+1)/2)\}.
\]
The order is \(2+C(s)\). These cases are forced by the parity of the last signed digit, and every branch gives an admissible prefix, proving exactness. At a fixed backward depth \(j\), any remaining integer differs from \(s/2^j\) by less than 1 because the omitted signed tail has magnitude less than \(2^j\). Thus memoization sees at most two integers per depth; this is a linear number of integer states in the bit length.

In particular the ordinary nonadjacent signed expansion (choose the odd digit according to the residue mod 4, then divide by 2) supplies a simple uniform bound. If \(L=\lfloor\log_2 s\rfloor\), then it uses at most \(L+1\) trailing digits, and no two nonzeros are adjacent, so the order is at most \(2+2(L+1)+\lfloor(L+1)/2\rfloor\). The dynamic program can be better because it prices length and nonzero digits jointly. For \(2^r-1\) the signed expansion \(2^r-1\) uses only the leading one and one negative digit: order at most \(2r+3\), compared with \(3r-1\) using the ordinary binary version of this compiler. In particular \(2^{30}-1\) uses 63 rather than 89 coordinates. For \(3^{20}\) it uses 74, compared with 76 for the nonadjacent representation and 80 for ordinary binary.

These are row-load-three presentations. They do not improve the denser [one-back-edge Fibonacci construction](https://github.com/eliottcassidy2000/math/blob/546b8e5017b375b9b2e0bfb43aee4cedd0553250/research/boolean-cube-prescribed-smith-groups-logarithmic-fibonacci-construction.md) in its unrestricted load regime. No column-load bound or global dimensional optimality is claimed. The exact replay checks pivot values for all \(2\le s\le16,384\), and finds 9,958 strict savings relative to ordinary binary in this architecture.

```js
function optimal(s){
 const M=new Map([[1n,[0,[]]]]);
 function find(s){
  if(M.has(s))return M.get(s);
  let b=null;
  for(const d of s%2n?[-1,1]:[0]){
   const [i,D]=find((s-BigInt(d))/2n),n=i+2+(d!==0);
   if(!b||n<b[0])b=[n,[...D,d]];
  }
  M.set(s,b);return b;
 }
 return find(s);
}
function matrix(D){
 const E=[[0,1],[1,2]], s=[1n,-1n,1n];let x=0,y=2,sg=1;
 function introduce(row){const a=s.length; s.push(-row.reduce((z,i)=>z+s[i],0n));E.push([...row,a]);return a;}
 for(let i=0;i<D.length;i++){
  const d=D[i], last=i===D.length-1;let args;
  if(d){const u=introduce([x,y]);args=[u,-sg*d===1?0:1];}
  else {args=[x,y];sg=-sg;}
  x=introduce(args);if(!last)y=introduce(args);
 }
 E.push([x]);if(E.length!==s.length||E.some(x=>x.length>3||new Set(x).size!==x.length))throw Error("row load");
 return [E,s[x]];
}
function naf(s){let x=[];while(s){const d=s&1n?2n-(s%4n):0n;x.push(Number(d));s=(s-d)/2n;}return x.reverse().slice(1);}
let saved=0;
for(let s=2n;s<=16384n;s++){
 let [c,D]=optimal(s),[M,t]=matrix(D);
 let bin=[...s.toString(2).slice(1)].map(Number);
 if(M.length!==c+2||(t!==s&&t!==-s)||M.length>matrix(naf(s))[0].length||M.length>matrix(bin)[0].length)throw Error([s,c,D]);
 if(M.length<matrix(bin)[0].length)saved++;
}
console.log(saved);
for(const s of [3n**20n,2n**30n-1n,255n])console.log(String(s),matrix(optimal(s)[1])[0].length);
```
