/**
 * @file matrix_service.c
 * @brief Реализация служебной части библиотеки разреженных матриц.
 */
#include "matrix_service.h"

#include <stdint.h>
#include <stdlib.h>

/* Создание, освобождение, ёмкость, проверка */

matrix_status create_matrix(size_t row_count, size_t col_count,
                            size_t capacity, sparse_matrix **mat_out)
{
    if (mat_out == NULL || row_count == 0 || col_count == 0 ||
        row_count == SIZE_MAX || capacity > SIZE_MAX / sizeof(double)) {
        return STATUS_ERROR_ARGUMENT;
    }

    sparse_matrix *mat_new = calloc(1, sizeof(sparse_matrix));
    if (mat_new == NULL) {
        return STATUS_ERROR_MEMORY;
    }
    mat_new->row_count = row_count;
    mat_new->col_count = col_count;
    mat_new->capacity  = capacity;
    mat_new->row_start = calloc(row_count + 1, sizeof(size_t));
    if (capacity > 0) {
        mat_new->values    = malloc(capacity * sizeof(double));
        mat_new->col_index = malloc(capacity * sizeof(size_t));
    }

    if (mat_new->row_start == NULL ||
        (capacity > 0 && (mat_new->values == NULL ||
                          mat_new->col_index == NULL))) {
        free_matrix(&mat_new);      /* освобождаем то, что успели выделить */
        return STATUS_ERROR_MEMORY;
    }
    *mat_out = mat_new;
    return STATUS_OK;
}

void free_matrix(sparse_matrix **mat)
{
    if (mat != NULL && *mat != NULL) {
        free((*mat)->values);
        free((*mat)->col_index);
        free((*mat)->row_start);
        free(*mat);
        *mat = NULL;
    }
}

matrix_status reserve_capacity(sparse_matrix *mat, size_t new_capacity)
{
    if (mat == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (new_capacity <= mat->capacity) {
        return STATUS_OK;
    }
    if (new_capacity > SIZE_MAX / sizeof(double)) {
        return STATUS_ERROR_MEMORY;
    }
    double *new_values = realloc(mat->values, new_capacity * sizeof(double));
    if (new_values == NULL) {
        return STATUS_ERROR_MEMORY;
    }
    mat->values = new_values;

    size_t *new_col_index = realloc(mat->col_index,
                                    new_capacity * sizeof(size_t));
    if (new_col_index == NULL) {
        return STATUS_ERROR_MEMORY;  /* values стал больше, данные целы */
    }
    mat->col_index = new_col_index;
    mat->capacity  = new_capacity;
    return STATUS_OK;
}

matrix_status validate_matrix(const sparse_matrix *mat_inp)
{
    if (mat_inp == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (mat_inp->row_start == NULL || mat_inp->row_count == 0 ||
        mat_inp->col_count == 0 ||
        mat_inp->nonzero_count > mat_inp->capacity ||
        mat_inp->row_start[0] != 0 ||
        mat_inp->row_start[mat_inp->row_count] != mat_inp->nonzero_count) {
        return STATUS_ERROR_FORMAT;
    }
    for (size_t row = 0; row < mat_inp->row_count; row++) {
        size_t row_begin = mat_inp->row_start[row];
        size_t row_end   = mat_inp->row_start[row + 1];
        if (row_begin > row_end) {
            return STATUS_ERROR_FORMAT;
        }
        for (size_t position = row_begin; position < row_end; position++) {
            size_t col = mat_inp->col_index[position];
            if (col >= mat_inp->col_count ||
                (position > row_begin &&
                 col <= mat_inp->col_index[position - 1])) {
                return STATUS_ERROR_FORMAT;
            }
        }
    }
    return STATUS_OK;
}

/* Сжатие и декомпрессия */

/** Считает ненулевые элементы обычной матрицы из total элементов. */
static size_t count_nonzero_dense(const double *dense, size_t total)
{
    size_t nonzero_total = 0;
    for (size_t index = 0; index < total; index++) {
        if (dense[index] != 0.0) {
            nonzero_total++;
        }
    }
    return nonzero_total;
}

/** Проверяет аргументы сжатия: матрица есть, размеры положительные,
    произведение row_count · col_count не переполняет size_t. */
static matrix_status check_dense_arguments(const double *dense,
                                           size_t row_count, size_t col_count)
{
    if (dense == NULL || row_count == 0 || col_count == 0 ||
        row_count > SIZE_MAX / col_count) {
        return STATUS_ERROR_ARGUMENT;
    }
    return STATUS_OK;
}

/** Переписывает ненулевые элементы строки row обычной матрицы в конец
    сжатой матрицы и запоминает, с какой позиции начинается строка. */
static void compress_row(const double *dense, size_t row, sparse_matrix *mat)
{
    mat->row_start[row] = mat->nonzero_count;
    for (size_t col = 0; col < mat->col_count; col++) {
        double value = dense[row * mat->col_count + col];
        if (value != 0.0) {
            mat->values[mat->nonzero_count]    = value;
            mat->col_index[mat->nonzero_count] = col;
            mat->nonzero_count++;
        }
    }
}

matrix_status compress_matrix(const double *dense, size_t row_count,
                              size_t col_count, sparse_matrix **mat_out)
{
    if (mat_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    sparse_matrix *mat_result = NULL;
    matrix_status  status     = check_dense_arguments(dense, row_count,
                                                      col_count);
    if (status == STATUS_OK) {
        size_t nonzero_total = count_nonzero_dense(dense,
                                                   row_count * col_count);
        status = create_matrix(row_count, col_count, nonzero_total,
                               &mat_result);
    }
    for (size_t row = 0; status == STATUS_OK && row < row_count; row++) {
        compress_row(dense, row, mat_result);
    }
    if (status == STATUS_OK) {
        mat_result->row_start[row_count] = mat_result->nonzero_count;
        *mat_out = mat_result;
    }
    return status;
}

/** Выделяет обычную матрицу row_count x col_count, заполненную нулями. */
static matrix_status create_dense_matrix(size_t row_count, size_t col_count,
                                         double **dense_out)
{
    if (row_count > SIZE_MAX / sizeof(double) / col_count) {
        return STATUS_ERROR_MEMORY;
    }
    double *dense = calloc(row_count * col_count, sizeof(double));
    if (dense == NULL) {
        return STATUS_ERROR_MEMORY;
    }
    *dense_out = dense;
    return STATUS_OK;
}

/** Записывает элементы строки row сжатой матрицы на их места
    в обычной матрице dense (остальные элементы строки уже равны нулю). */
static void decompress_row(const sparse_matrix *mat, size_t row, double *dense)
{
    for (size_t position = mat->row_start[row];
         position < mat->row_start[row + 1]; position++) {
        size_t col = mat->col_index[position];
        dense[row * mat->col_count + col] = mat->values[position];
    }
}

matrix_status decompress_matrix(const sparse_matrix *mat_inp,
                                double **dense_out)
{
    if (dense_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    double       *dense  = NULL;
    matrix_status status = validate_matrix(mat_inp);

    if (status == STATUS_OK) {
        status = create_dense_matrix(mat_inp->row_count, mat_inp->col_count,
                                     &dense);
    }
    for (size_t row = 0; status == STATUS_OK && row < mat_inp->row_count;
         row++) {
        decompress_row(mat_inp, row, dense);
    }
    if (status == STATUS_OK) {
        *dense_out = dense;
    }
    return status;
}

/* Сведения о матрице */

matrix_status count_nonzero(const sparse_matrix *mat_inp, size_t *count_out)
{
    if (mat_inp == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (count_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    *count_out = mat_inp->nonzero_count;
    return STATUS_OK;
}

matrix_status calculate_memory(const sparse_matrix *mat_inp,
                               memory_info *info_out)
{
    matrix_status status = validate_matrix(mat_inp);

    if (status == STATUS_OK && info_out == NULL) {
        status = STATUS_ERROR_ARGUMENT;
    }
    if (status == STATUS_OK) {
        double row_count    = (double)mat_inp->row_count;
        double col_count    = (double)mat_inp->col_count;
        double dense_bytes  = row_count * col_count * sizeof(double);
        double sparse_bytes =
            (double)mat_inp->capacity * (sizeof(double) + sizeof(size_t)) +
            (row_count + 1.0) * sizeof(size_t) + sizeof(sparse_matrix);

        info_out->dense_bytes    = (size_t)dense_bytes;
        info_out->sparse_bytes   = (size_t)sparse_bytes;
        info_out->saving_percent =
            (dense_bytes - sparse_bytes) / dense_bytes * 100.0;
    }
    return status;
}

/* Доступ к элементам */

/** Ищет в строке row позицию столбца col (или место для вставки). */
static size_t find_position(const sparse_matrix *mat, size_t row, size_t col)
{
    size_t position = mat->row_start[row];
    size_t row_end  = mat->row_start[row + 1];
    while (position < row_end && mat->col_index[position] < col) {
        position++;                     /* номера столбцов возрастают */
    }
    return position;
}

matrix_status get_element(const sparse_matrix *mat_inp, size_t row,
                          size_t col, double *value_out)
{
    if (mat_inp == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (value_out == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    if (row >= mat_inp->row_count || col >= mat_inp->col_count) {
        return STATUS_ERROR_RANGE;
    }
    size_t position = find_position(mat_inp, row, col);
    if (position < mat_inp->row_start[row + 1] &&
        mat_inp->col_index[position] == col) {
        *value_out = mat_inp->values[position];
    } else {
        *value_out = 0.0;               /* элемент не хранится, значит 0 */
    }
    return STATUS_OK;
}

matrix_status set_element(sparse_matrix *mat, size_t row, size_t col,
                          double value)
{
    if (mat == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (row >= mat->row_count || col >= mat->col_count) {
        return STATUS_ERROR_RANGE;
    }

    size_t position = find_position(mat, row, col);
    int    found    = position < mat->row_start[row + 1] &&
                      mat->col_index[position] == col;

    if (found && value != 0.0) {                   /* замена значения   */
        mat->values[position] = value;
    } else if (found) {                            /* удаление элемента */
        for (size_t index = position; index + 1 < mat->nonzero_count;
             index++) {
            mat->values[index]    = mat->values[index + 1];
            mat->col_index[index] = mat->col_index[index + 1];
        }
        mat->nonzero_count--;
        for (size_t next_row = row + 1; next_row <= mat->row_count;
             next_row++) {
            mat->row_start[next_row]--;
        }
    } else if (value != 0.0) {                     /* вставка элемента  */
        if (mat->nonzero_count == mat->capacity) {
            size_t new_capacity = mat->capacity == 0 ? 4 : mat->capacity * 2;
            matrix_status status = reserve_capacity(mat, new_capacity);
            if (status != STATUS_OK) {
                return status;
            }
        }
        for (size_t index = mat->nonzero_count; index > position; index--) {
            mat->values[index]    = mat->values[index - 1];
            mat->col_index[index] = mat->col_index[index - 1];
        }
        mat->values[position]    = value;
        mat->col_index[position] = col;
        mat->nonzero_count++;
        for (size_t next_row = row + 1; next_row <= mat->row_count;
             next_row++) {
            mat->row_start[next_row]++;
        }
    }
    return STATUS_OK;
}

/* Генерация случайной матрицы */

/** Простой генератор псевдослучайных чисел (xorshift), даёт число 0..1. */
static double next_random(unsigned *state)
{
    *state ^= *state << 13;
    *state ^= *state >> 17;
    *state ^= *state << 5;
    return (double)*state / 4294967296.0;
}

/** Дописывает элемент в конец матрицы, при нехватке места удваивает её. */
static matrix_status append_element(sparse_matrix *mat, size_t col,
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

/** Уменьшает массивы до числа ненулевых, чтобы не было лишнего запаса. */
static void shrink_to_fit(sparse_matrix *mat)
{
    if (mat->nonzero_count > 0 && mat->nonzero_count < mat->capacity) {
        double *new_values = realloc(mat->values,
                                     mat->nonzero_count * sizeof(double));
        size_t *new_col_index = NULL;
        if (new_values != NULL) {
            mat->values   = new_values;
            new_col_index = realloc(mat->col_index,
                                    mat->nonzero_count * sizeof(size_t));
        }
        if (new_col_index != NULL) {
            mat->col_index = new_col_index;
            mat->capacity  = mat->nonzero_count;
        }
    }
}

matrix_status generate_matrix(size_t row_count, size_t col_count,
                              generator_config config,
                              sparse_matrix **mat_out)
{
    if (mat_out == NULL || config.density < 0.0 || config.density > 1.0) {
        return STATUS_ERROR_ARGUMENT;
    }
    double expected = config.density * (double)row_count * (double)col_count;
    sparse_matrix *mat_new = NULL;
    matrix_status status = create_matrix(row_count, col_count,
                                         (size_t)expected + row_count,
                                         &mat_new);
    unsigned state = config.seed == 0 ? 2463534242u : config.seed;

    for (size_t row = 0; status == STATUS_OK && row < row_count; row++) {
        mat_new->row_start[row] = mat_new->nonzero_count;
        for (size_t col = 0; status == STATUS_OK && col < col_count; col++) {
            if (next_random(&state) < config.density) {
                double value = 1.0 + (double)(int)(9.0 * next_random(&state));
                status = append_element(mat_new, col, value);
            }
        }
    }
    if (status == STATUS_OK) {
        mat_new->row_start[row_count] = mat_new->nonzero_count;
        shrink_to_fit(mat_new);
        *mat_out = mat_new;
    } else {
        free_matrix(&mat_new);
    }
    return status;
}

/* Вывод */

matrix_status print_matrix(const sparse_matrix *mat_inp, FILE *stream)
{
    if (mat_inp == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (stream == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    for (size_t row = 0; row < mat_inp->row_count; row++) {
        size_t position = mat_inp->row_start[row];
        for (size_t col = 0; col < mat_inp->col_count; col++) {
            double value = 0.0;
            if (position < mat_inp->row_start[row + 1] &&
                mat_inp->col_index[position] == col) {
                value = mat_inp->values[position];
                position++;
            }
            fprintf(stream, "%9.3g", value);
        }
        fputc('\n', stream);
    }
    return STATUS_OK;
}

/** Печатает массив size_t в виде «имя = (a, b, c)». */
static void print_index_array(FILE *stream, const char *name,
                              const size_t *array, size_t length)
{
    fprintf(stream, "  %-10s = (", name);
    for (size_t index = 0; index < length; index++) {
        fprintf(stream, index == 0 ? "%zu" : ", %zu", array[index]);
    }
    fprintf(stream, ")\n");
}

matrix_status print_csr(const sparse_matrix *mat_inp, FILE *stream)
{
    if (mat_inp == NULL) {
        return STATUS_ERROR_NO_DATA;
    }
    if (stream == NULL) {
        return STATUS_ERROR_ARGUMENT;
    }
    fprintf(stream, "  %-10s = (", "values");
    for (size_t index = 0; index < mat_inp->nonzero_count; index++) {
        fprintf(stream, index == 0 ? "%g" : ", %g", mat_inp->values[index]);
    }
    fprintf(stream, ")\n");
    print_index_array(stream, "col_index", mat_inp->col_index,
                      mat_inp->nonzero_count);
    print_index_array(stream, "row_start", mat_inp->row_start,
                      mat_inp->row_count + 1);
    return STATUS_OK;
}

const char *status_text(matrix_status status)
{
    switch (status) {
    case STATUS_OK:                   return "успешно";
    case STATUS_ERROR_ARGUMENT:       return "некорректный аргумент";
    case STATUS_ERROR_NO_DATA:        return "нет данных: матрица не создана";
    case STATUS_ERROR_MEMORY:         return "не хватило памяти";
    case STATUS_ERROR_SIZE:           return "размеры матриц несовместимы";
    case STATUS_ERROR_RANGE:          return "индекс вне границ матрицы";
    case STATUS_ERROR_FORMAT:         return "нарушена структура CSR";
    case STATUS_NOT_IMPLEMENTED:      return "операция пока не реализована";
    }
    return "неизвестный код";
}
