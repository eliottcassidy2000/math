# Balanced binary windows move the power-four cutoff beyond one half

This extends the [short-arc classification](https://github.com/eliottcassidy2000/math/blob/b9c7f843d7d87ef9941fa90d6e986ac65972ac95/research/gilbreath-power-four-complete-prime-grid-test-below-half.md) using the balance observation in the parallel source analysis. For the geometric tower \(1,4,\ldots,Q\) in the named four-phase model, if \(\liminf\log Q/\log n\ge\beta_0>1\), then the necessary primorial exponent is **strictly greater than \(1/2\)**. Exact enhanced window certificates give the following lower bounds:

| \(\beta_0\) | fixed arc width | lower bound for \(\liminf\log g_{\min}/n\) |
| --- | --- | --- |
| \(6/5\) | \(250040/10^6\) | \(6250/12499\) |
| \(4/3\) | \(253500/10^6\) | \(500/993\) |
| \(7/5\) | \(264700/10^6\) | \(2500/4853\) |

These are necessary conditions in the wheel model. No corresponding upper bounds, actual-prime runs, or extension to all \(Q/n\to\infty\) are claimed.

## Balance from the overshoot

In a real interval \(I\ni0\) of width \(\delta=1/4+\epsilon<1/3\), write the lifted orbit as \(x_{i+1}=4x_i+1/2-b_i\). Because \(I\) contains 0 and has width less than \(1/3\), the integer carry is \(b_i\in\{0,1\}\). Comparing two equal-length subwords gives \(d_{i+1}=4d_i-c_i\) with \(|d_i|\le\delta\) and \(c_i\in\{-1,0,1\}\). Immediately after \(c_i=1\) we have \(d_{i+1}\le4\epsilon\); intervening zero differences multiply this by four. A second \(+1\) can occur only if the incoming difference times four is at least \(1-\delta\). Reflect for two \(-1\)'s. Thus the nonzero differences in comparisons of length \(j\) alternate if \(4^j\epsilon<1-\delta\). Their total is consequently in \(\{-1,0,1\}\). In an \(L\)-letter window it is enough to check \(j\le\lfloor L/2\rfloor\): if an unequal-count pair of equal-length substrings overlaps, the shared portion cancels, producing a disjoint counterexample of no greater length.

At width \(1/4\) all finite carry words therefore satisfy binary balance. For any fixed \(L\), taking \(\epsilon=\tfrac12\,4^{-\lfloor L/2\rfloor}\) still forces every \(L\)-window to be balanced. The [balanced-word formula](https://arxiv.org/abs/2103.13619) gives only \(O(L^3)\) such words. This uses the same distinction as the archive's [Sturmian partial-sum test](https://github.com/eliottcassidy2000/math/blob/401154815921b93818c2e886b81b1b333502f3ee/01-canon/theorems/THM-536-lrc-seven-sector-sturmian-partial-sum-reframe.md): the shared bounded state constrains all comparison windows, not just one pair.

## From entropy to exceptional prime grids

Choose \(\beta\) between 1 and \(\min(\beta_0,2)\) and truncate the tower at \(Q'=n^{\beta+o(1)}\). If the \(L\)-window language has at most \(O((Q')^h)\) full words for the truncated height, with \(h<1-1/\beta\), then each word admits an initial interval of length \(O(1/Q')\), by the restriction on the final affine iterate. Distinct unit rational grid phases at odd primes \(p\le n\) are at least \(1/n^2\) apart. Thus at most \(O((Q')^h(1+n^2/Q'))=o(n/\log n)\) primes can have a passing unit phase. Every other prime below \(tn\), \(t<1/(3-4\delta)\), has allowed width at most \(3/4-1/(4t)+O(1/p)<\delta\) and must divide \(g\). The difference between the actual phase displacement and the continuum half-turn is \(1/(2p)\), absorbed by the strict margin. The prime number theorem then implies the lower bound \(1/(3-4\delta)\). Given any \(\beta_0>1\), choose \(L\) large so that the nonoverlapping balanced-block entropy \(\log_4(O(L^3))/L<1-1/\beta\). This gives the strict improvement for all fixed polynomial heights.

## Exact overlapping-window certificates

At the larger widths in the table, construct all feasible 20-bit words. With \(y=2x\), write \(y_i=4^i y_0+C_i\) and \(C_{i+1}=4C_i+1-2b_i\); a word is feasible exactly when the rational inequalities \(|y_i-y_j|\le2\delta\) for all pairs, including the anchor \(0\), have a solution for \(y_0\). Use each word as an edge from its 19-bit prefix to suffix. The maximum row sum \(M_T\) of the \(T\)-th adjacency power bounds the number of full words by \(O((Q')^h)\) with \(h=(\log_4 M_T)/T\), via the submultiplicative row-sum bound and a constant-length remainder. The following integer comparisons certify strict \(h<1-1/\beta_0\), allowing the required truncation:

- Width 250040/1000000: 1092 edges, 904 vertices, T=768, M_T=40079762678657984267727647461984053769596343731810394024367499782459131223304; M_T^6<4^768.
- Width 253500/1000000: 3656 edges, 2688 vertices, T=192, M_T=1955682094182119927754789787; M_T^4<4^192.
- Width 264700/1000000: 13444 edges, 9138 vertices, T=512, M_T=8973201265802269470802362156576080541714540948677849362790888041733177997348410624034427; M_T^7<4^1024.

~~~js

function cert(L,a,b,T=128){
 a=BigInt(a);b=BigInt(b);const p=Array.from({length:L+1},(_,i)=>4n**BigInt(i));
 const words=[];
 function dfs(i,word,C,lo,ld,hi,hd){
  if(i>L){words.push(word);return;}
  for(let bit=0;bit<2;bit++){
   const ci=4n*C.at(-1)+1n-2n*BigInt(bit);let x=lo,xd=ld,y=hi,yd=hd;
   for(let j=-1;j<i;j++){
    const s=p[i]-(j<0?0n:p[j]),c=ci-(j<0?0n:C[j]),l=-2n*a-b*c,h=2n*a-b*c;
    if(l*xd>x*s){x=l;xd=s;}if(h*yd<y*s){y=h;yd=s;}
   }
   if(x*yd<=y*xd)dfs(i+1,2*word+bit,[...C,ci],x,xd,y,yd);
  }
 }
 dfs(1,0,[0n],-2n*a,1n,2n*a,1n);
 const K=2**(L-1),d=new Map();for(const w of words){const x=w>>1,y=w%K;if(!d.has(x))d.set(x,[]);if(!d.has(y))d.set(y,[]);d.get(x).push(y);}
 let v=new Map([...d.keys()].map(x=>[x,1n]));
 for(let j=0;j<T;j++)v=new Map([...d].map(([x,Y])=>[x,Y.reduce((s,y)=>s+v.get(y),0n)]));
 const M=[...v.values()].reduce((a,b)=>a>b?a:b);return {L,a:String(a),b:String(b),T,edges:words.length,vertices:d.size,M:String(M),h:Math.log(Number(M))/Math.log(4)/T};
}

for (const [a,T,n,d] of [[250040,768,1,6],[253500,192,1,4],[264700,512,2,7]]) {
  const r=cert(20,a,1000000,T);
  if(BigInt(r.M)**BigInt(d)>=4n**BigInt(n*T)) throw Error('entropy threshold');
  console.log(r);
}
~~~
