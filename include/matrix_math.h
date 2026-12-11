/**
 * @file matrix_math.h
 * @brief Математическая часть библиотеки. Все операции работают прямо
 *        с форматом CSR и не восстанавливают обычную матрицу.
 */
#ifndef MATRIX_MATH_H
#define MATRIX_MATH_H

#include "matrix_types.h"

/** Транспонирует матрицу: mat_out = mat_inp^T. */
matrix_status transpose_matrix(const sparse_matrix *mat_inp,
                               sparse_matrix **mat_out);

/** Складывает матрицы одного размера: mat_out = mat_a + mat_b. */
matrix_status add_matrices(const sparse_matrix *mat_a,
                           const sparse_matrix *mat_b,
                           sparse_matrix **mat_out);

/** Умножает матрицы: mat_out = mat_a * mat_b. */
matrix_status multiply_matrices(const sparse_matrix *mat_a,
                                const sparse_matrix *mat_b,
                                sparse_matrix **mat_out);

/** Обращение матрицы. Заглушка: всегда возвращает STATUS_NOT_IMPLEMENTED. */
matrix_status inverse_matrix(const sparse_matrix *mat_inp,
                             sparse_matrix **mat_out);

/** Ранг матрицы. Заглушка: всегда возвращает STATUS_NOT_IMPLEMENTED. */
matrix_status matrix_rank(const sparse_matrix *mat_inp, size_t *rank_out);

#endif /* MATRIX_MATH_H */
