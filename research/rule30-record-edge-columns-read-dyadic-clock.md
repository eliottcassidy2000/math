# Rule 30's period-doubling columns read the dyadic clock exactly

For the [single-seed moving-edge odometer](https://github.com/eliottcassidy2000/math/blob/0a5c3220ac9bfbbbe690154d3f694a9e21f4fb9b/research/rule30-left-edge-orbit-closure-dyadic-odometer.md), let m_j be the smallest positive occupied moving index at time 2^j. This is the first prefix whose period exceeds 2^j. Then
```
b_(m_j)(t+2^j) = b_(m_j)(t) XOR 1
```
for every t≥0. Indeed the earlier columns have periods dividing 2^j, and their XOR forcing for the next coordinate adds 1 over a lap from t=0, by definition of m_j. The forcing is periodic, so the XOR over any cyclic shift of the lap is the same. In particular m_j strictly increases, and the column has exact period 2^(j+1).

Thus the j-th record column is the j-th bit of time XOR a function of lower time bits. At depth J the map from t mod 2^J to the J named record columns m_0,…,m_(J−1) is a triangular bijection. Under a uniform time phase this record bank consists of independent fair bits, including joint balance on any subset of marks. Its J binary readings are information-theoretically optimal for reconstructing the full phase. For a single record column, its sign has Fourier support only on odd frequency indices at period 2^(j+1), since the half-period translation negates it; distinct record columns have disjoint spectral support when lifted to a common period.

Here is an exact finite read of the first ten indices, using only 26 columns; updates go right to left to retain old values:
```js
const x=new Uint8Array(26);x[0]=1;const R=[];
for(let t=1;t<=512;t++){
 for(let j=25;j>0;j--)x[j]^=x[j-1]|(x[j-2]||0);
 if((t&(t-1))===0)R.push(x.findIndex((b,j)=>j>0&&b));
}
if(R.join()!=="1,3,4,6,7,9,15,16,24,25")throw Error(R);
```

This is a balanced register on the *actual single-seed orbit*, not an ensemble of random initial conditions. The stationary center is still a different read: it takes column t at phase t, and need not land on, or inherit the spectral property of, a record column. The transfer to that diagonal is the remaining step.
