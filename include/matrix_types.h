/**
 * @file matrix_types.h
 * @brief Общие типы библиотеки: структура разреженной матрицы в формате CSR,
 *        коды состояния, сведения о памяти и настройки.
 */
#ifndef MATRIX_TYPES_H
#define MATRIX_TYPES_H

#include <stddef.h>

/**
 * @brief Разреженная матрица в формате CSR (сжатое хранение по строкам).
 *
 * Сначала идут данные матрицы (ненулевые значения), затем индексы,
 * которые описывают положение значений, затем служебные поля.
 */
typedef struct {
    double *values;         /**< ненулевые значения по строкам           */
    size_t *col_index;      /**< номер столбца для каждого значения      */
    size_t *row_start;      /**< начало каждой строки, row_count + 1 шт. */
    size_t  row_count;      /**< число строк m                           */
    size_t  col_count;      /**< число столбцов n                        */
    size_t  nonzero_count;  /**< число записанных ненулевых значений     */
    size_t  capacity;       /**< размер массивов values и col_index      */
} sparse_matrix;

/** @brief Код состояния, который возвращают функции библиотеки. */
typedef enum {
    STATUS_OK = 0,               /**< успешное выполнение                 */
    STATUS_ERROR_ARGUMENT,       /**< некорректный аргумент               */
    STATUS_ERROR_NO_DATA,        /**< нет матрицы (передано ПУСТО)        */
    STATUS_ERROR_MEMORY,         /**< не хватило динамической памяти      */
    STATUS_ERROR_SIZE,           /**< размеры матриц несовместимы         */
    STATUS_ERROR_RANGE,          /**< индекс за границей матрицы          */
    STATUS_ERROR_FORMAT,         /**< нарушена структура CSR              */
    STATUS_NOT_IMPLEMENTED       /**< операция пока не реализована        */
} matrix_status;

/** @brief Результат расчёта объёма памяти, в байтах. */
typedef struct {
    size_t dense_bytes;     /**< обычная матрица m x n                   */
    size_t sparse_bytes;    /**< вся структура CSR                       */
    double saving_percent;  /**< экономия памяти, %                      */
} memory_info;

/** @brief Настройки генератора случайной разреженной матрицы. */
typedef struct {
    double   density;   /**< доля ненулевых элементов, 0..1              */
    unsigned seed;      /**< начальное число генератора                  */
} generator_config;

#endif /* MATRIX_TYPES_H */
