
/* Motor de medida. ejemplos.py lo pega al final de N_particulas.c (cuyo main
   pasa a llamarse main_original): no se compila por separado.
   Uso: ./a.out pasos   ->  segundos por paso y estado final con 17 cifras. */
#include <stdlib.h>
#include <time.h>

int main(int argc, char **argv)
{
    static double x[N_par],y[N_par],z[N_par],v_x[N_par],v_y[N_par],v_z[N_par];
    double p_x=0.0,p_y=0.0,p_z=0.0,masa=0.0;
    long i,j,pasos=atol(argv[1]);
    struct timespec t0,t1;

    G_Un=1000.0; epsilon=1.0; h=0.0001;
    for(i=0;i<N_par;i++)
    {
	M[i]=1.0+i;
	x[i]=((double)N_par*i + 10);
	y[i]=68*sqrt((double)i) + 13;
	z[i]=N_par*sin(6.28*i/N_par)+18;
	/* en doble precision, como en Python; el original pasa por float */
	v_x[i]=(double)i/(double)(10*N_par);
	v_y[i]=2*v_x[i];
	v_z[i]=v_x[i];
	p_x+=M[i]*v_x[i]; p_y+=M[i]*v_y[i]; p_z+=M[i]*v_z[i];
	masa+=M[i];
    }
    for(i=0;i<N_par;i++)
    {
	v_x[i]-=p_x/masa; v_y[i]-=p_y/masa; v_z[i]-=p_z/masa;
    }

    clock_gettime(CLOCK_MONOTONIC,&t0);
    for(j=0;j<pasos;j++)
	Evoluciona_dt(x,y,z,v_x,v_y,v_z);
    clock_gettime(CLOCK_MONOTONIC,&t1);

    printf("%.9e\n",((t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec))/pasos);
    for(i=0;i<N_par;i++)
	printf("%.17g %.17g %.17g %.17g %.17g %.17g\n",
	       x[i],y[i],z[i],v_x[i],v_y[i],v_z[i]);
    return 0;
}
