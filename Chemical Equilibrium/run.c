#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define NT 5
#define NP 4
#define TOL 1e-10
#define ITER_MAX 500

double R=8.314;
double Z=0.5;

double T[NT]={1500,2000,2500,3000,3500};
double P[NP]={0.1,1,10,100};

double gCO[NT]={-243674,-285948,-327245,-367684,-407347};
double gCO2[NT]={-396352,-396410,-396152,-395562,-394620};

/* Nonlinear equation */
double function(double x,double deltaG,double temp,double pressure){

    double term1,term2;

    term1=x*sqrt(1-2*Z+Z*x)*sqrt(pressure);
    term2=(2*Z-(1+Z)*x)*exp(-deltaG/(R*temp));

    return term1-term2;
}

/* Derivative of the nonlinear equation */
double derivative(double x, double deltaG,double temp, double pressure){

    double a,exponential;

    a=1-2*Z+Z*x;
    exponential=exp(-deltaG/(R*temp));

    return sqrt(a)*sqrt(pressure)+x*Z*sqrt(pressure)/(2*sqrt(a))+(1+Z)*exponential;
}

/* Newton-Raphson method */
int NR_method(double deltaG,double temp,double pressure,double *x,int *iterations){

    double f,fd;

    *x=0.1; //initial guess

    for(int i=0;i<ITER_MAX;i++){
        f=function(*x,deltaG,temp,pressure);

        if(fabs(f)<TOL){
            *iterations=i;
            return 1;
        }

        fd=derivative(*x,deltaG,temp,pressure);
        *x=*x-f/fd;
    }

    *iterations=ITER_MAX;
    return 0;
}

int main(){
    FILE *fptr=fopen("results.txt","w");

    if (fptr==NULL){
        printf("Error opening output file\n");
    }

    double deltaG,x;
    double XCO,XCO2,XO2;
    int iterations;

    fprintf(fptr,"T(K) P(atm) Iterations "
                  "X_CO2 X_CO X_O2\n");

    for (int i=0;i<NT;i++){
        /* Standard Gibbs energy change, J/mol */
        deltaG=gCO[i]-gCO2[i];

        for (int j=0;j<NP;j++){
            NR_method(deltaG,T[i],P[j],&x,&iterations);

            /* Calculate mole fractions */
            XCO=x;
            XO2=0.5*x;
            XCO2=1-XCO-XO2;

            fprintf(fptr,"%.0f %.4f %d ""%.6e %.6e %.6e\n",
                    T[i],P[j],iterations,XCO2,XCO,XO2);
        }
    }

    fclose(fptr);

    return 0;
}