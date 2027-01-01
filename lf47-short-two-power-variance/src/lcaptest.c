#include <stdio.h>
#include <math.h>
#include <gmp.h>
int main(){ mpz_t X; mpz_init_set_str(X,"72057594037932617",10); double P0d=268435456.0, LP0=log(P0d);
 long ex2; double dm=mpz_get_d_2exp(&ex2,X); double lcap=log(dm)+ex2*0.6931471805599453-LP0;
 printf("dm=%.20g ex2=%ld lcap=%.20g LP0=%.20g diff=%.3g test(lcap>LP0)=%d\n",dm,ex2,lcap,LP0,lcap-LP0,lcap>LP0); return 0; }
