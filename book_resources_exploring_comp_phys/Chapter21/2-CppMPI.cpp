#include <stdio.h>
#include <mpi.h>

int main(int argc, char **argv)
{
    int myRank, numProcs;
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
    MPI_Comm_size(MPI_COMM_WORLD, &numProcs);

    double a = double(myRank + 2);
    double b = double(myRank + 3);
    double myElement = a * b;

    MPI_Send(&myElement, 1, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);

    if(myRank == 0)
    {
        double dotProduct = 0.0;
        for(int i=0; i<numProcs; i++)
        {
            double rxData = 0.0;
            MPI_Recv(&rxData, 1, MPI_DOUBLE, i, 0, MPI_COMM_WORLD, 
              MPI_STATUS_IGNORE);
            dotProduct+=  rxData;
        }

        printf("dot product = %g\r\n", dotProduct);
    }

    MPI_Finalize();
    return 0;
}

