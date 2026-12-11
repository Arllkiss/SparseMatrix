/**
 * @file matrix_math.c
 * @brief Реализация математической части библиотеки.
 *
 * Каждая операция обходит только ненулевые элементы: для строки row
 * это позиции от row_start[row] до row_start[row + 1] - 1.
 * Обычная (плотная) матрица нигде не создаётся.
 */
#include "matrix_math.h"
#include "matrix_service.h"

#include <stdlib.h>

/* Вспомогательные подпрограммы */

/** Дописывает элемент в конец матрицы, при нехватке места удваивает её. */
static matrix_status append_value(sparse_matrix *mat, size_t col,
                                  double value)
{
    if (mat->nonzero_count == mat->capacity) {
        matrix_status status = reserve_capacity(mat, mat->capacity * 2 + 4);
        if (status != STATUS_OK) {
            return status;
        }
    }
    mat->values[mat->nonzero_count]    = value;
    mat->col_index[mat->nonzero_count] = col;
    mat->nonzero_count++;
    return STATUS_OK;
}

/** Номер столбца в позиции position или col_count, если строка кончилась. */
static size_t column_at(const sparse_matrix *mat, size_t position,
                        size_t row_end)
{
    return position < row_end ? mat->col_index[position] : mat->col_count;
}

/** Проверяет, что обе матрицы есть и их размеры совпадают. */
static matrix_status check_add_arguments(const sparse_matrix *mat_a,
                                         const sparse_matrix *mat_b)
{
    if (mat_a == NULL || mat_b == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (mat_a->row_count != mat_b->row_count ||
        mat_a->col_count != mat_b->col_count) {
        return STATUS_ERROR_SIZE;
    }
    return STATUS_OK;
}

/** Проверяет, что обе матрицы есть и число столбцов A равно числу строк B. */
static matrix_status check_multiply_arguments(const sparse_matrix *mat_a,
                                              const sparse_matrix *mat_b)
{
    if (mat_a == NULL || mat_b == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (mat_a->col_count != mat_b->row_count) {
        return STATUS_ERROR_SIZE;
    }
    return STATUS_OK;
}

/** Создаёт вектор длины length, заполненный нулями. */
static matrix_status create_vector(size_t length, double **vector_out)
{
    double *vector = calloc(length, sizeof(double));
    if (vector == NULL) {
        return STATUS_ERROR_MEMORY;
    }
    *vector_out = vector;
    return STATUS_OK;
}

/** Переносит ненулевые суммы из accumulator в результат и обнуляет его. */
static matrix_status gather_row(double *accumulator, size_t col_count,
                                sparse_matrix *mat_out)
{
    matrix_status status = STATUS_OK;
    for (size_t col = 0; status == STATUS_OK && col < col_count; col++) {
        if (accumulator[col] != 0.0) {
            status = append_value(mat_out, col, accumulator[col]);
            accumulator[col] = 0.0;
        }
    }
    return status;
}

/* Транспонирование */

/** Шаг 1. Считает элементы в каждом столбце исходной матрицы:
    количество для столбца col пишется в row_start[col + 1] результата. */
static void count_columns(const sparse_matrix *mat_inp,
                          sparse_matrix *mat_result)
{
    for (size_t position = 0; position < mat_inp->nonzero_count;
         position++) {
        size_t col = mat_inp->col_index[position];
        mat_result->row_start[col + 1]++;
    }
}

/** Шаг 2. Накопительные суммы: row_start[row] становится началом строки. */
static void accumulate_starts(sparse_matrix *mat_result)
{
    for (size_t row = 1; row <= mat_result->row_count; row++) {
        mat_result->row_start[row] += mat_result->row_start[row - 1];
    }
}

/** Шаг 3. Раскладывает элементы по строкам результата. Элемент (row, col)
    попадает в строку col; row_start[col] сдвигается на следующую позицию. */
static void scatter_elements(const sparse_matrix *mat_inp,
                             sparse_matrix *mat_result)
{
    for (size_t row = 0; row < mat_inp->row_count; row++) {
        for (size_t position = mat_inp->row_start[row];
             position < mat_inp->row_start[row + 1]; position++) {
            size_t col    = mat_inp->col_index[position];
            size_t target = mat_result->row_start[col];
            mat_result->values[target]    = mat_inp->values[position];
            mat_result->col_index[target] = row;
            mat_result->row_start[col]    = target + 1;
        }
    }
}

/** Шаг 4. После шага 3 row_start[row] указывает на конец строки:
    сдвигает массив на одну позицию вправо и ставит row_start[0] = 0. */
static void restore_starts(sparse_matrix *mat_result)
{
    for (size_t row = mat_result->row_count; row > 0; row--) {
        mat_result->row_start[row] = mat_result->row_start[row - 1];
    }
    mat_result->row_start[0] = 0;
}

matrix_status transpose_matrix(const sparse_matrix *mat_inp,
                               sparse_matrix **mat_out)
{
    if (mat_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    sparse_matrix *mat_result = NULL;
    matrix_status  status     = validate_matrix(mat_inp);

    if (status == STATUS_OK) {
        status = create_matrix(mat_inp->col_count, mat_inp->row_count,
                               mat_inp->nonzero_count, &mat_result);
    }
    if (status == STATUS_OK) {
        count_columns(mat_inp, mat_result);
        accumulate_starts(mat_result);
        scatter_elements(mat_inp, mat_result);
        restore_starts(mat_result);
        mat_result->nonzero_count = mat_inp->nonzero_count;
        *mat_out = mat_result;
    }
    return status;
}

/* Сложение */

/** Складывает строку row матриц A и B слиянием двух упорядоченных списков
    столбцов и дописывает ненулевые суммы в конец результата. */
static void add_rows(const sparse_matrix *mat_a, const sparse_matrix *mat_b,
                     size_t row, sparse_matrix *mat_result)
{
    size_t position_a = mat_a->row_start[row];
    size_t end_a      = mat_a->row_start[row + 1];
    size_t position_b = mat_b->row_start[row];
    size_t end_b      = mat_b->row_start[row + 1];

    mat_result->row_start[row] = mat_result->nonzero_count;
    while (position_a < end_a || position_b < end_b) {
        size_t col_a = column_at(mat_a, position_a, end_a);
        size_t col_b = column_at(mat_b, position_b, end_b);
        size_t col   = col_a < col_b ? col_a : col_b;      /* min */
        double value = 0.0;
        if (col_a == col) {               /* элемент A в столбце col */
            value += mat_a->values[position_a];
            position_a++;
        }
        if (col_b == col) {               /* элемент B в столбце col */
            value += mat_b->values[position_b];
            position_b++;
        }
        if (value != 0.0) {
            /* место выделено заранее (N_A + N_B), ошибки быть не может */
            append_value(mat_result, col, value);
        }
    }
}

matrix_status add_matrices(const sparse_matrix *mat_a,
                           const sparse_matrix *mat_b,
                           sparse_matrix **mat_out)
{
    if (mat_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    sparse_matrix *mat_result = NULL;
    matrix_status  status     = check_add_arguments(mat_a, mat_b);

    if (status == STATUS_OK) {
        status = create_matrix(mat_a->row_count, mat_a->col_count,
                               mat_a->nonzero_count + mat_b->nonzero_count,
                               &mat_result);
    }
    for (size_t row = 0; status == STATUS_OK && row < mat_a->row_count;
         row++) {
        add_rows(mat_a, mat_b, row, mat_result);
    }
    if (status == STATUS_OK) {
        mat_result->row_start[mat_result->row_count] =
            mat_result->nonzero_count;
        *mat_out = mat_result;
    }
    return status;
}

/* Умножение */

/** Накапливает в accumulator строку row произведения A · B: это сумма
    строк B с номерами col_index[position_a], умноженных на a[row][...]. */
static void accumulate_row(const sparse_matrix *mat_a,
                           const sparse_matrix *mat_b, size_t row,
                           double *accumulator)
{
    for (size_t position_a = mat_a->row_start[row];
         position_a < mat_a->row_start[row + 1]; position_a++) {
        size_t row_b   = mat_a->col_index[position_a];
        double value_a = mat_a->values[position_a];
        for (size_t position_b = mat_b->row_start[row_b];
             position_b < mat_b->row_start[row_b + 1]; position_b++) {
            size_t col = mat_b->col_index[position_b];
            accumulator[col] += value_a * mat_b->values[position_b];
        }
    }
}

matrix_status multiply_matrices(const sparse_matrix *mat_a,
                                const sparse_matrix *mat_b,
                                sparse_matrix **mat_out)
{
    if (mat_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    sparse_matrix *mat_result  = NULL;
    double        *accumulator = NULL;   /* одна строка результата */
    matrix_status  status      = check_multiply_arguments(mat_a, mat_b);

    if (status == STATUS_OK) {
        status = create_matrix(mat_a->row_count, mat_b->col_count,
                               mat_a->nonzero_count + mat_b->nonzero_count,
                               &mat_result);
    }
    if (status == STATUS_OK) {
        status = create_vector(mat_b->col_count, &accumulator);
    }
    for (size_t row = 0; status == STATUS_OK && row < mat_a->row_count;
         row++) {
        mat_result->row_start[row] = mat_result->nonzero_count;
        accumulate_row(mat_a, mat_b, row, accumulator);
        status = gather_row(accumulator, mat_b->col_count, mat_result);
    }
    if (status == STATUS_OK) {
        mat_result->row_start[mat_result->row_count] =
            mat_result->nonzero_count;
        *mat_out = mat_result;
    } else {
        free_matrix(&mat_result);      /* mat_result становится ПУСТО */
    }
    free(accumulator);
    return status;
}

/* Заглушки: предусмотрены архитектурой, пока не реализованы.
   Ничего не вычисляют, не меняют аргументы и не выделяют память. */

matrix_status inverse_matrix(const sparse_matrix *mat_inp,
                             sparse_matrix **mat_out)
{
    (void)mat_inp;
    (void)mat_out;
    return STATUS_NOT_IMPLEMENTED;
}

matrix_status matrix_rank(const sparse_matrix *mat_inp, size_t *rank_out)
{
    (void)mat_inp;
    (void)rank_out;
    return STATUS_NOT_IMPLEMENTED;
}
