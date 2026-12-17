#include "Tridiagonals.h"



/**
 * Метод прогонки
 * n - число уравнений (строк матрицы) = B.size()
 * C - диагональ, лежащая над главной (нумеруется: [0;n-2])
 * B - главная диагональ матрицы A (нумеруется: [0;n-1])
 * A - диагональ, лежащая под главной (нумеруется: [1;n-1])
 * F - правая часть (столбец)
 * Возвращает решение. B и F принимаются по значению: алгоритм их портит.
 */
std::vector<double> solve_tridiagonals(const std::vector<double>& A, std::vector<double> B,
                                       const std::vector<double>& C, std::vector<double> F)
{
	int n = (int)B.size();
	std::vector<double> res(n);
	double temp;

	for (int i = 1; i < n; i++)
	{
		temp = A[i] / B[i - 1];
		B[i] = B[i] - temp * C[i - 1];
		F[i] = F[i] - temp * F[i - 1];
	}

	res[n - 1] = F[n - 1] / B[n - 1];

	for (int i = n - 2; i >= 0; i--)
	{
		res[i] = (F[i] - C[i] * res[i + 1]) / B[i];
	}

	return res;
}

std::vector<Vec3> solve_tridiagonals_blocks(const std::vector<Mat3>& A, std::vector<Mat3> B,
                                       const std::vector<Mat3>& C, std::vector<Vec3> F)
{
	int n = (int)B.size();
	std::vector<Vec3> res(n);
	Mat3 temp;

	for (int i = 1; i < n; i++)
	{
		temp =  A[i] * B[i - 1].inverse();
		B[i] = B[i] - temp * C[i - 1];
		F[i] = F[i] - temp * F[i - 1];
	}

	res[n - 1] =B[n - 1].inverse() *  F[n - 1];

	for (int i = n - 2; i >= 0; i--)
	{
		res[i] = B[i].inverse() * (F[i] - C[i] * res[i + 1]);
	}

	return res;

}