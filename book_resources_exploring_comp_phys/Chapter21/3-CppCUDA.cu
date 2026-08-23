#include <stdio.h>
#include <cuda.h>

__global__ void vecMul(float* C)
{
    int i = threadIdx.x;
    C[i] = float((i + 2)*(i + 3));
}

int main()
{
    int N = 10;
    int size = sizeof(float)*N;
    float* hC = new float[N];;
    float* C;

    cudaMalloc(&C, size);
    vecMul<<<1, N>>>(C);
    cudaMemcpy(hC, C, size, cudaMemcpyDeviceToHost);

    float dotProduct = 0.0f;
    for(int i=0; i<N; i++)
    {
        dotProduct+= hC[i];
    }

    printf("dot product = %g\r\n", dotProduct);

    cudaFree(C);
    delete [] hC;
    return 0;
}

