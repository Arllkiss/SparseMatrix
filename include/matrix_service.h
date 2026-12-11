/**
 * @file matrix_service.h
 * @brief Служебная часть библиотеки: создание и освобождение матрицы,
 *        проверка, сжатие и декомпрессия, доступ к элементам,
 *        расчёт памяти, генерация и вывод.
 */
#ifndef MATRIX_SERVICE_H
#define MATRIX_SERVICE_H

#include <stdio.h>
#include "matrix_types.h"

/** Создаёт пустую матрицу row_count x col_count, массивы на capacity элементов. */
matrix_status create_matrix(size_t row_count, size_t col_count,
                            size_t capacity, sparse_matrix **mat_out);

/** Освобождает матрицу и записывает ПУСТО (NULL) в указатель. */
void free_matrix(sparse_matrix **mat);

/** Увеличивает размер массивов values и col_index до new_capacity. */
matrix_status reserve_capacity(sparse_matrix *mat, size_t new_capacity);

/** Проверяет, что структура CSR не нарушена. */
matrix_status validate_matrix(const sparse_matrix *mat_inp);

/** Сжимает обычную матрицу (массив по строкам) в формат CSR. */
matrix_status compress_matrix(const double *dense, size_t row_count,
                              size_t col_count, sparse_matrix **mat_out);

/** Восстанавливает обычную матрицу (массив по строкам) из формата CSR. */
matrix_status decompress_matrix(const sparse_matrix *mat_inp,
                                double **dense_out);

/** Возвращает число ненулевых элементов матрицы. */
matrix_status count_nonzero(const sparse_matrix *mat_inp, size_t *count_out);

/** Считает объём памяти обычной матрицы, структуры CSR и экономию. */
matrix_status calculate_memory(const sparse_matrix *mat_inp,
                               memory_info *info_out);

/** Возвращает элемент (row, col); если он не хранится, возвращает 0. */
matrix_status get_element(const sparse_matrix *mat_inp, size_t row,
                          size_t col, double *value_out);

/** Записывает элемент (row, col): вставляет, заменяет или удаляет. */
matrix_status set_element(sparse_matrix *mat, size_t row, size_t col,
                          double value);

/** Создаёт случайную разреженную матрицу по настройкам config. */
matrix_status generate_matrix(size_t row_count, size_t col_count,
                              generator_config config,
                              sparse_matrix **mat_out);

/** Печатает матрицу в обычном виде. */
matrix_status print_matrix(const sparse_matrix *mat_inp, FILE *stream);

/** Печатает массивы CSR: values, col_index, row_start. */
matrix_status print_csr(const sparse_matrix *mat_inp, FILE *stream);

/** Возвращает текст кода состояния. */
const char *status_text(matrix_status status);

#endif /* MATRIX_SERVICE_H */
