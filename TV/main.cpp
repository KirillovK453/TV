#include <iostream>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <algorithm>
#include <iomanip>

using namespace std;

int main()
{
    srand((unsigned int)time(0));

    // Task 1

    double sigma;
    int n;

    cout << "Rayleigh distribution" << endl;

    cout << "Enter sigma: ";
    cin >> sigma;

    cout << "Enter n: ";
    cin >> n;

    if (!cin || sigma <= 0 || n <= 0)
    {
        cout << "Error!" << endl;
        return 1;
    }

    vector<double> x(n);

    for (int i = 0; i < n; i++)
    {
        // [*1] Uniform random number
        double u = (rand() + 1.0) / (RAND_MAX + 2.0);

        // [*2] Rayleigh distribution
        x[i] = sigma * sqrt(-2.0 * log(1.0 - u));
    }

    // [*3] Sorted sample
    sort(x.begin(), x.end());

    cout << "\nSorted sample:" << endl;

    for (int i = 0; i < n; i++)
    {
        cout << "X[" << i + 1 << "] = " << x[i] << endl;
    }

    // Task 2

    const double PI = 3.141592653589793;

    // [*4] Mathematical expectation
    double M = sigma * sqrt(PI / 2.0);

    

    // [*5] Sample mean
    double sum = 0;

    for (int i = 0; i < n; i++)
    {
        sum += x[i];
    }

    double mean = sum / n;



    // [*6] Mean deviation
    double deltaM = fabs(M - mean);



    // [*7] Theoretical variance
    double D = (4.0 - PI) / 2.0 * sigma * sigma;



    // [*8] Sample variance
    double sum2 = 0;

    for (int i = 0; i < n; i++)
    {
        sum2 += (x[i] - mean) * (x[i] - mean);
    }

    double S2 = sum2 / n;

 
    // [*9] Variance deviation
    double deltaD = fabs(D - S2);


    // [*10] Sample median
    double median;

    if (n % 2 == 0)
    {
        median = (x[n / 2 - 1] + x[n / 2]) / 2.0;
    }
    else
    {
        median = x[n / 2];
    }

   

    // [*11] Sample range
    double R = x[n - 1] - x[0];

    // Table of numerical characteristics

    cout << fixed << setprecision(6);
    cout << left;

    cout << "\n+--------------------------------+----------------+\n";

    cout << "| " << setw(30) << "Characteristic"
        << " | " << setw(14) << "Value" << " |\n";

    cout << "+--------------------------------+----------------+\n";

    cout << "| " << setw(30) << "Mathematical expectation"
        << " | " << setw(14) << M << " |\n";

    cout << "| " << setw(30) << "Sample mean"
        << " | " << setw(14) << mean << " |\n";

    cout << "| " << setw(30) << "Mean deviation"
        << " | " << setw(14) << deltaM << " |\n";

    cout << "| " << setw(30) << "Theoretical variance"
        << " | " << setw(14) << D << " |\n";

    cout << "| " << setw(30) << "Sample variance"
        << " | " << setw(14) << S2 << " |\n";

    cout << "| " << setw(30) << "Variance deviation"
        << " | " << setw(14) << deltaD << " |\n";

    cout << "| " << setw(30) << "Sample median"
        << " | " << setw(14) << median << " |\n";

    cout << "| " << setw(30) << "Sample range"
        << " | " << setw(14) << R << " |\n";

    cout << "+--------------------------------+----------------+\n";

    return 0;
}