# Half-integer fold probes usually remove the signed-moment anchor

The [squared-energy reconstruction](https://github.com/eliottcassidy2000/math/blob/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03/research/gilbreath_fold_squared_pair_energy_exact_sparse_tomography_20261214.md) recovers heights from the signed first moment and fold losses. Without that anchor there is a genuine two-height example. For three or more distinct heights the ambiguity disappears if driver reads are available on the half-integer grid. The data are squared pair-energy losses and the known number of labels (or total positive mass).

Let w_i be the positive label multiplicities at h_1<...<h_k in a known finite integer interval, and W=sum w_i. Divide the squared pair-energy loss by four:
   
    P(b)=L(b)R(b),
    L(b)=sum_i w_i(b-h_i)_+,   R(b)=sum_i w_i(h_i-b)_+.

Each unit cell has no integer height in its open interior, so its values at the two endpoints and the midpoint recover the whole quadratic on that cell. No approximation is involved. This is a literal positive-integer programmable-driver test on a rescaled batch: double every height and the tape, read at integer driver 2b, and divide the resulting squared losses by four. Those chosen probes need not be available from actual prime appends.

For k≥2, P is positive precisely in the open interval between the two extreme heights. The strict interior heights are exactly the upward derivative jumps of P. At h_i the jump is w_i (L(h_i)+R(h_i))>0, by differentiating the two hinge sums on the two sides. Thus the observations determine the complete support.

Write s_i for the mass through h_i. On (h_i,h_(i+1)) the coefficient of b² in P is -s_i(W-s_i). The two candidate masses at that cut sum to W. Suppose two positive histograms produce the same P on the same support. At each cut their cumulative masses agree or sum to W. Both cumulative sequences are strictly increasing. Hence they can differ at **at most one** cut: their sum is strictly increasing, so it takes the value W at most once. If they differ at cut i, then only w_i,w_(i+1) change, by opposite amounts. Choose an interval between consecutive heights other than this cut (possible for k≥3). Both altered masses lie on one side of that interval, changing its corresponding first moment by a nonzero constant, while leaving the other first moment unchanged and strictly positive. This contradicts equality of P. Therefore the two histograms coincide.

Algorithmically take the smaller of the two roots at every cut: these smaller roots are first increasing and then decreasing, since the true s_i crosses W/2 at most once. A tied peak at two consecutive indices forces the lower root first and upper root second. Only a unique peak can be assigned to either side; test the at most two resulting cumulative profiles against any one untouched noncentral interval. Equivalently one can scan every possible crossing and compare the reconstructed quadratics; no signed first moment is needed.

For k=2 the only ambiguity is swapping the two endpoint multiplicities, and this is unavoidable even with every real driver. For k=1 there is no loss at all and the position remains unreadable from loss alone. A full integer grid is not enough even for k=3: masses (1,1,2) and (2,1,1) at three consecutive heights have the same total and integer-grid loss, yet differ at half-integers. Thus a half-step provides a sharp improvement in the universal integer-lattice sampling class. This is a reconstruction theorem for a common batch, not a bound on a prime wall.

## Replay

The following grouped 51,777 bounded histograms by energy-loss transcripts, checked all observed half-grid collisions against the theorem, and found the integer-grid ambiguity. The nearby [correlated-boundary audit](https://github.com/eliottcassidy2000/math/blob/2244e38c93aeb247b7b678351c61bc98930ac191/research/gilbreath_correlated_boundary_marginals_two_jumps_apex_exponential_20261214.md) is why this claim is about a single *common* batch, not a joint distribution recovered from two marginal scans.

```js
console.log((()=>{
function key(w,half){let a=[];for(let t=0;t<=(w.length-1)*(half?2:1);t++){
 const b=half?t/2:t;let L=0,R=0;
 for(let i=0;i<w.length;i++){L+=w[i]*Math.max(b-i,0);R+=w[i]*Math.max(i-b,0)}a.push(4*L*R)
 }let n=w.reduce((a,b)=>a+b,0);return n+'|'+a.join()
}
const P=new Map(),Q=new Map();let intCollision=null,tests=0;
function recur(w,N){
 if(w.length!==8){for(let j=0;j<=Math.min(4,N);j++)recur([...w,j],N-j);return}
 const S=w.map((v,i)=>v?i:-1).filter(i=>i>=0);if(S.length<2)return;
 const k=key(w,true),o=P.get(k);if(o&&String(o)!==String(w)){
   if(S.length!==2||o[S[0]]!==w[S[1]]||o[S[1]]!==w[S[0]])throw Error('unexpected half-grid collision');
 }else P.set(k,w);
 if(S.length>=3){const h=key(w,false),u=Q.get(h);if(u&&String(u)!==String(w))intCollision??=[u,w,h];else Q.set(h,w)}
 tests++;
}
recur([],11);
return {tests,intCollision}

})());
```
