\\ Run in this file's directory. The previous audit also tests the descent matrix at controls.
default(parisize,250000000);
read("../septic_double_prime_seams_20261203/selmer_matrix.gp");
for(i=1,2,p=[2647,3761][i]; print("p,2p,7p at ",p,": ",apply(t->selmer(t,1),[p,2*p,7*p])));
ck(selmer(5294,1)==[2,0,[79],[],matrix(0,2)],"all golden places at 5294");
m=selmer(7522,1);q=425145794387;
ck(m[1..4]==[2,0,[109,3761],[q]] && m[5][1,1]==1,"golden column at 7522");
ck(isprime(q) && kronecker(q,5)==-1 && polisirreducible(Mod(1,q)*(x^7-7*x^5+14*x^3-7*x-3)),"independent golden local failure");
for(i=1,2,t=[5294,7522][i];E=tate(t);A=ellminimalmodel(elltwist(E,5));B=ellminimalmodel(elltwist(ellinit(ellisogeny(E,[0,0],1)),5));rs=apply(C->ellrank(C)[1..3],[A,B]);print("t ",t," conductor ",ellglobalred(A)[1]," rank data on both curves ",rs);ck(rs==if(i==1,[[0,2,0],[0,2,0]],[[0,0,0],[0,0,0]]),"rank bounds"));
