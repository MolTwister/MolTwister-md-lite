#include <stdio.h>

void exampleFunction()
{
    int variable1 = 54;
    int variable2 = 23;
    int result = 0;

    printf("variable1 is \%i\r\n", variable1);
    printf("variable2 is \%i\r\n", variable2);
    do
    {
        result = result + (variable1 + variable2);
        printf("result is now \%i\r\n", result);

    } while(result <= 2000);
    printf("Final result is now \%i\r\n", result);
}

int main()
{
    exampleFunction();   
    return 0;
}

