#include <iostream>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <algorithm>
#include <iomanip>

using namespace std;

// 12** Theoretical distribution function
double F(double x, double sigma)
{
    if (x < 0)
    {
        return 0;
    }

    return 1.0 - exp(-(x * x) / (2.0 * sigma * sigma));
}

// 13** Empirical distribution function
double Fn(double value, const vector<double>& x, int n)
{
    int count = 0;

    for (int i = 0; i < n; i++)
    {
        if (x[i] < value)
        {
            count++;
        }
        else
        {
            break;
        }
    }

    return (double)count / n;
}

// 15** Theoretical probability density
double f(double x, double sigma)
{
    if (x < 0)
    {
        return 0;
    }

    return (x / (sigma * sigma)) *
        exp(-(x * x) / (2.0 * sigma * sigma));
}

int main()
{
    srand((unsigned int)time(0));

    // Task 1

    double sigma;
    int n;

    cout << "Variant 8" << endl;
    cout << "Molecular collision speed" << endl;
    cout << "Rayleigh distribution with parameter sigma" << endl;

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
        // 1** Uniform random number
        double u = (rand() + 1.0) / (RAND_MAX + 2.0);

        // 2** Rayleigh distribution
        x[i] = sigma * sqrt(-2.0 * log(1.0 - u));
    }

    // 3** Sorted sample
    sort(x.begin(), x.end());

    cout << "\nSorted sample:" << endl;

    for (int i = 0; i < n; i++)
    {
        cout << "X[" << i + 1 << "] = " << x[i] << endl;
    }

    // Task 2

    const double PI = 3.141592653589793;

    // 4** Mathematical expectation
    double M = sigma * sqrt(PI / 2.0);

    // 5** Sample mean
    double sum = 0;

    for (int i = 0; i < n; i++)
    {
        sum += x[i];
    }

    double mean = sum / n;

    // 6** Mean deviation
    double deltaM = fabs(M - mean);

    // 7** Theoretical variance
    double D = (4.0 - PI) / 2.0 * sigma * sigma;

    // 8** Sample variance
    double sum2 = 0;

    for (int i = 0; i < n; i++)
    {
        sum2 += (x[i] - mean) * (x[i] - mean);
    }

    double S2 = sum2 / n;

    // 9** Variance deviation
    double deltaD = fabs(D - S2);

    // 10** Sample median
    double median;

    if (n % 2 == 0)
    {
        median = (x[n / 2 - 1] + x[n / 2]) / 2.0;
    }
    else
    {
        median = x[n / 2];
    }

    // 11** Sample range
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

    // 14** Maximum distribution deviation
    double Dn = 0;

    // 12** 13** 14** Distribution function table

    cout << "\nDistribution functions\n";

    cout << "+--------------+--------------+--------------+--------------+--------------+\n";

    cout << "| " << setw(12) << "x"
        << " | " << setw(12) << "F(x)"
        << " | " << setw(12) << "Fn(x)"
        << " | " << setw(12) << "D+"
        << " | " << setw(12) << "D-" << " |\n";

    cout << "+--------------+--------------+--------------+--------------+--------------+\n";

    for (int i = 0; i < n; i++)
    {
        double Fx = F(x[i], sigma);
        double Fnx = Fn(x[i], x, n);

        double Dplus = (double)(i + 1) / n - Fx;
        double Dminus = Fx - (double)i / n;

        if (Dplus > Dn)
        {
            Dn = Dplus;
        }

        if (Dminus > Dn)
        {
            Dn = Dminus;
        }

        cout << "| " << setw(12) << x[i]
            << " | " << setw(12) << Fx
            << " | " << setw(12) << Fnx
            << " | " << setw(12) << Dplus
            << " | " << setw(12) << Dminus << " |\n";
    }

    cout << "+--------------+--------------+--------------+--------------+--------------+\n";

    cout << "\nMaximum deviation Dn = " << Dn << endl;

    // 16** Histogram

    int m;

    cout << "Enter number of intervals: ";
    cin >> m;

    if (!cin || m <= 0)
    {
        cout << "Error!" << endl;
        return 1;
    }

    double h = x[n - 1] / m;

    int pos = 0;
    double area = 0;

    cout << "\nHistogram, h = " << h << endl;

    cout << setw(12) << "Left"
        << setw(12) << "Right"
        << setw(12) << "z"
        << setw(8) << "nj"
        << setw(12) << "f(z)"
        << setw(12) << "Height" << endl;

    for (int i = 0; i < m; i++)
    {
        double a = i * h;
        double b = (i + 1) * h;

        if (i == m - 1)
        {
            b = x[n - 1];
        }

        double z = (a + b) / 2.0;

        int nj = 0;

        while (pos < n && (x[pos] < b || i == m - 1))
        {
            nj++;
            pos++;
        }

        double height = nj / (n * h);

        area += height * h;

        cout << setw(12) << a
            << setw(12) << b
            << setw(12) << z
            << setw(8) << nj
            << setw(12) << f(z, sigma)
            << setw(12) << height << endl;
    }

    cout << "Total count = " << pos << endl;
    cout << "Histogram area = " << area << endl;
    return 0;
}