#include "spr_core.h"
#include "spr_lagrangian.h"
#include "spr_port_hamiltonian.h"
#include "spr_passivity.h"
#include "spr_projection.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#define TOL 1e-6
static int tests_run = 0, tests_passed = 0;

#define TST(n) do{tests_run++;printf("  %-20s... ",#n);fflush(stdout);}while(0)
#define PASS() do{tests_passed++;printf("PASSED\n");}while(0)
#define FAIL(m) do{printf("FAILED: %s\n",m);}while(0)
#define CHK(c,m) do{if(!(c)){FAIL(m);return;}}while(0)

static void t_create(void){TST(create);SPR_Matrix*m=spr_matrix_create(3,4);CHK(m&&m->rows==3,"create");spr_matrix_set(m,0,0,5.0);CHK(fabs(spr_matrix_get(m,0,0)-5.0)<TOL,"set");spr_matrix_free(m);PASS();}
static void t_eye(void){TST(eye);SPR_Matrix*m=spr_matrix_eye(4);CHK(m&&fabs(spr_matrix_get(m,0,0)-1.0)<TOL,"eye");spr_matrix_free(m);PASS();}
static void t_mul(void){TST(mul);SPR_Matrix*a=spr_matrix_create(2,2);SPR_Matrix*b=spr_matrix_create(2,2);spr_matrix_set(a,0,0,1);spr_matrix_set(a,0,1,2);spr_matrix_set(a,1,0,3);spr_matrix_set(a,1,1,4);spr_matrix_set(b,0,0,5);spr_matrix_set(b,0,1,6);spr_matrix_set(b,1,0,7);spr_matrix_set(b,1,1,8);SPR_Matrix*d=spr_matrix_mul(a,b);CHK(d&&fabs(spr_matrix_get(d,0,0)-19.0)<TOL,"mul");spr_matrix_free(a);spr_matrix_free(b);spr_matrix_free(d);PASS();}
static void t_det(void){TST(det);SPR_Matrix*m=spr_matrix_create(2,2);spr_matrix_set(m,0,0,4);spr_matrix_set(m,0,1,7);spr_matrix_set(m,1,0,2);spr_matrix_set(m,1,1,6);CHK(fabs(spr_matrix_det_2x2(m)-10.0)<TOL,"det");SPR_Matrix*inv=spr_matrix_inv_2x2(m);CHK(inv&&fabs(spr_matrix_get(inv,0,0)-0.6)<TOL,"inv");spr_matrix_free(m);spr_matrix_free(inv);PASS();}
static void t_eigen(void){TST(eigen);SPR_Matrix*A=spr_matrix_create(2,2);spr_matrix_set(A,0,0,3);spr_matrix_set(A,0,1,4);spr_matrix_set(A,1,0,4);spr_matrix_set(A,1,1,-3);double r[2],im[2];spr_matrix_eigen_2x2(r,im,A);CHK(fabs(r[0]*r[0]+r[1]*r[1]-50.0)<1.0,"eigen");spr_matrix_free(A);PASS();}
static void t_sym(void){TST(symmetry);SPR_Matrix*m=spr_matrix_create(3,3);spr_matrix_set(m,0,0,2);spr_matrix_set(m,0,1,1);spr_matrix_set(m,1,0,1);spr_matrix_set(m,1,1,2);spr_matrix_set(m,1,2,1);spr_matrix_set(m,2,1,1);spr_matrix_set(m,2,2,2);CHK(spr_matrix_is_symmetric(m,TOL),"sym");CHK(spr_matrix_is_positive_definite(m,TOL),"pd");spr_matrix_free(m);PASS();}
static void t_chol(void){TST(cholesky);SPR_Matrix*A=spr_matrix_create(2,2);spr_matrix_set(A,0,0,4);spr_matrix_set(A,0,1,2);spr_matrix_set(A,1,0,2);spr_matrix_set(A,1,1,3);SPR_Matrix*L=spr_matrix_create(2,2);CHK(spr_matrix_cholesky(L,A)==0,"chol");spr_matrix_free(A);spr_matrix_free(L);PASS();}
static void t_norm(void){TST(norms);SPR_Matrix*m=spr_matrix_create(2,2);spr_matrix_set(m,0,0,3);spr_matrix_set(m,1,1,4);CHK(fabs(spr_matrix_norm_frobenius(m)-5.0)<TOL,"frob");spr_matrix_free(m);PASS();}
static void t_rank(void){TST(rank);SPR_Matrix*m=spr_matrix_create(3,3);spr_matrix_set(m,0,0,1);spr_matrix_set(m,0,1,2);spr_matrix_set(m,0,2,3);spr_matrix_set(m,1,0,2);spr_matrix_set(m,1,1,4);spr_matrix_set(m,1,2,6);spr_matrix_set(m,2,0,3);spr_matrix_set(m,2,1,6);spr_matrix_set(m,2,2,9);int rk=spr_matrix_rank(m,1e-8);CHK(rk==1,"rank should be 1");spr_matrix_free(m);PASS();}
static void t_stab(void){TST(stability);SPR_System*sys=spr_system_create("s",SPR_STRUCT_NONE,2,1,1);CHK(sys!=NULL,"create");spr_matrix_set(sys->A,0,0,-1);spr_matrix_set(sys->A,1,1,-2);CHK(spr_system_is_stable(sys),"stable");spr_system_free(sys);PASS();}
static void t_gram(void){TST(gramian);SPR_System*sys=spr_system_create("g",SPR_STRUCT_NONE,2,1,1);CHK(sys,"create");spr_matrix_set(sys->A,0,0,-1);spr_matrix_set(sys->A,1,1,-2);spr_matrix_set(sys->B,0,0,1);spr_matrix_set(sys->B,1,0,1);spr_matrix_set(sys->C,0,0,1);spr_matrix_set(sys->C,0,1,1);SPR_GramianPair*gp=spr_gramian_create(2);CHK(gp&&spr_gramian_compute(gp,sys)==0,"gram");CHK(gp->hankel_sv[0]>=0,"hsv");spr_gramian_free(gp);spr_system_free(sys);PASS();}
static void t_bt(void){TST(balanced_trunc);SPR_System*sys=spr_system_create("b",SPR_STRUCT_NONE,4,1,1);CHK(sys,"create");for(int i=0;i<4;i++)spr_matrix_set(sys->A,i,i,-(i+1));spr_matrix_set(sys->B,0,0,1);spr_matrix_set(sys->C,0,0,1);SPR_ReducedModel*rom=spr_projection_balanced_truncation(sys,2);CHK(rom&&rom->r==2,"bt");CHK(rom->error_bound>=0,"err");spr_reduced_free(rom);spr_system_free(sys);PASS();}
static void t_arn(void){TST(arnoldi);SPR_System*sys=spr_system_create("a",SPR_STRUCT_NONE,4,1,1);CHK(sys,"create");for(int i=0;i<4;i++)spr_matrix_set(sys->A,i,i,-(i+1));spr_matrix_set(sys->B,0,0,1);spr_matrix_set(sys->C,0,0,1);SPR_ReducedModel*rom=spr_projection_arnoldi(sys,2,0.0);CHK(rom,"arnoldi");spr_reduced_free(rom);spr_system_free(sys);PASS();}
static void t_rlc(void){TST(rlc);double R[]={1,1},L[]={1e-3,1e-3},C[]={1e-6,1e-6};SPR_System*sys=spr_system_rlc_circuit("r",2,R,L,C);CHK(sys&&sys->n==4,"rlc");spr_system_free(sys);PASS();}
static void t_so(void){TST(second_order);SPR_SO_System*so=spr_so_mass_spring_chain("ch",3,1.0,0.1,10.0);CHK(so&&so->n2==3,"so");CHK(spr_so_check_symmetry(so,TOL),"sym");double w[3];CHK(spr_so_natural_frequencies(so,w,3)>0,"freq");SPR_System*fo=spr_so_to_first_order(so);CHK(fo&&fo->n==6,"so2fo");spr_system_free(fo);spr_so_free(so);PASS();}
static void t_ph(void){TST(port_hamiltonian);SPR_PH_System*ph=spr_ph_two_mass_oscillator("2m",1.0,2.0,10.0,0.1);CHK(ph!=NULL,"ph create");CHK(ph->n==4,"ph order");spr_ph_free(ph);PASS();}
static void t_beam(void){TST(beam);SPR_SO_System*b=spr_so_euler_bernoulli_beam("bm",5,1.0,1000.0,1.0);CHK(b&&b->n2==5,"beam");spr_so_free(b);PASS();}

int main(void){
    printf("=== SPR Tests ===\n\n");
    t_create();t_eye();t_mul();t_det();t_eigen();t_sym();t_chol();
    t_norm();t_rank();t_stab();t_gram();t_bt();t_arn();
    t_rlc();t_so();t_ph();t_beam();
    printf("\n=== %d/%d tests passed ===\n",tests_passed,tests_run);
    return (tests_passed==tests_run)?0:1;
}
