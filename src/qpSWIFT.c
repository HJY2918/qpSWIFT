/*********************************************************************************************************
* Main Program Module 
* 
* Solves a QP of the form 
* 
* min : 0.5*x'Px + c'x 
* s.t.  Gx <= h 
*       Ax = b 
* 
* P, G and A are to be supplied in Column Compressed Storage Format 
* No error checking is performed; It is assumed that the matrices supplied are consistent in size and data type 
* Permutation Matrix is supplied as a vector equal to the dimension of the kkt matrix
*
*
* Permutation Matrix matlab Syntax
*
* kkt = [P	A'	G']
*       [A	0	0]
*       [G	0	-I]
Permut = amd(kkt) - 1;

*********************************************************************************************************/

#include "qpSWIFT.h"

/* Setup Function 
* Allocates memory for all the variables 
* Solves for the initial condition [x0,y0,z0,s0] 
* Solves the result of LDL_symbolic and uses it for subsequent iterations */

/*!
 * @brief qpSWIFT entry point Function
 *
 * @param[out] myQP		QP structure with all the fields written
 * @param[in]  n		Number of equality constraints, must be non-zero
 * @param[in]  m		Number of inequality constraints, must be non-zero
 * @param[in]  p		Number of equality constraints, can be zero if none specified
 * @param[in]  Pjc		jc vector of P matrix in Compressed Coulmn Storage format; required
 * @param[in]  Pir		ir vector of P matrix in Compressed Coulmn Storage format; required
 * @param[in]  Ppr		pr vector of P matrix in Compressed Coulmn Storage format; required
 * @param[in]  Ajc		jc vector of A matrix in Compressed Coulmn Storage format; can be set to NULL if not needed
 * @param[in]  Air		ir vector of A matrix in Compressed Coulmn Storage format; can be set to NULL if not needed
 * @param[in]  Apr		pr vector of A matrix in Compressed Coulmn Storage format; can be set to NULL if not needed
 * @param[in]  Gjc		jc vector of G matrix in Compressed Coulmn Storage format; required
 * @param[in]  Gir		ir vector of G matrix in Compressed Coulmn Storage format; required
 * @param[in]  Gpr		pr vector of G matrix in Compressed Coulmn Storage format; required
 * @param[in]  c		c vector
 * @param[in]  h		h vector
 * @param[in]  b		b vector
 * @param[in]  sigma_d	entering parameter; default value is 0.0
 * @param[in]  Permut	permutation vector of the KKT matrix; can be set to NULL to use the default AMD ordering
 * 						
 * 
 * -> takes input in dense matrix format only \n
 * -> no error checking is performed \n
 * 
 * 
 */

QP *QP_SETUP(qp_int n, qp_int m, qp_int p, qp_int *Pjc, qp_int *Pir, qp_real *Ppr, qp_int *Ajc, qp_int *Air, qp_real *Apr, qp_int *Gjc, qp_int *Gir, qp_real *Gpr, qp_real *c, qp_real *h, qp_real *b, qp_real sigma_d, qp_int *Permut)
{
	qp_timer tsetup;
	tic(&tsetup);
	qp_int kkt_nnz, kkt_m;
	qp_int idx;
	QP *myQP;
	myQP = (QP *)MALLOC(sizeof(QP));

	/* Initialise Settings */
	myQP->options = (settings *)MALLOC(sizeof(settings));
	myQP->options->abstol = ABSTOL;
	myQP->options->reltol = RELTOL;
	myQP->options->maxit = MAXIT;
	myQP->options->sigma = SIGMA;
	myQP->options->verbose = VERBOSE;
	/* Initialise Settings */

	/* Initialise Stats */
	myQP->stats_ = (stats *)MALLOC(sizeof(stats));
	myQP->stats_->Flag = QP_FATAL;
	myQP->stats_->IterationCount = 0;
	myQP->stats_->alpha_p = 0.0;
	myQP->stats_->alpha_d = 0.0;
	/* Initialise Stats */

	/* Initalize Matrices */

	myQP->n = n;
	myQP->m = m;

	if (Apr && Ajc && Air && b && p != 0)
	{
		myQP->p = p;
		myQP->A = (smat *)MALLOC(sizeof(smat));
		myQP->b = b;
		SparseMatrixSetup(myQP->p, myQP->n, Ajc[myQP->n], Ajc, Air, Apr, myQP->A);
	}
	else
	{
		myQP->p = 0;
		myQP->A = NULL;
		myQP->At = NULL;
		myQP->b = NULL;
	}

	myQP->P = (smat *)MALLOC(sizeof(smat));
	SparseMatrixSetup(myQP->n, myQP->n, Pjc[myQP->n], Pjc, Pir, Ppr, myQP->P);
	myQP->G = (smat *)MALLOC(sizeof(smat));
	SparseMatrixSetup(myQP->m, myQP->n, Gjc[myQP->n], Gjc, Gir, Gpr, myQP->G);
	myQP->c = c;
	myQP->h = h;
	myQP->sigma_d = sigma_d;

	/* Allocate Memory for Transpose of Matrix */
	if (myQP->A)
	{
		myQP->At = (smat *)MALLOC(sizeof(smat));
		myQP->At->jc = (qp_int *)MALLOC((myQP->A->m + 1) * sizeof(qp_int));
		myQP->At->ir = (qp_int *)MALLOC(myQP->A->nnz * sizeof(qp_int));
		myQP->At->pr = (qp_real *)MALLOC(myQP->A->nnz * sizeof(qp_real));
		SparseMatrixSetup(myQP->A->n, myQP->A->m, myQP->A->nnz, myQP->At->jc, myQP->At->ir, myQP->At->pr, myQP->At);
		SparseMatrixTranspose(myQP->A, myQP->At);
	}

	myQP->Gt = (smat *)MALLOC(sizeof(smat));
	myQP->Gt->jc = (qp_int *)MALLOC((myQP->G->m + 1) * sizeof(qp_int));
	myQP->Gt->ir = (qp_int *)MALLOC(myQP->G->nnz * sizeof(qp_int));
	myQP->Gt->pr = (qp_real *)MALLOC(myQP->G->nnz * sizeof(qp_real));
	SparseMatrixSetup(myQP->G->n, myQP->G->m, myQP->G->nnz, myQP->Gt->jc, myQP->Gt->ir, myQP->Gt->pr, myQP->Gt);
	SparseMatrixTranspose(myQP->G, myQP->Gt);
	/* Allocate Memory for Transpose of Matrix */

	myQP->x = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));
	if (myQP->A)
	{
		myQP->y = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->z = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->s = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->rx = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	if (myQP->A)
	{
		myQP->ry = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->rz = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->delta = (qp_real *)MALLOC((myQP->n + myQP->m + myQP->p) * sizeof(qp_real));
	myQP->delta_x = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	if (myQP->A)
	{
		myQP->delta_y = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->delta_z = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->delta_s = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->ds = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->lambda = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->temp = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	/* Initialise KKT Matrix */
	if (myQP->A)
	{
		kkt_nnz = myQP->P->nnz + (2 * myQP->G->nnz) + myQP->G->m + (2 * myQP->A->nnz);
		kkt_m = myQP->P->n + myQP->A->m + myQP->G->m;
	}
	else
	{
		kkt_nnz = myQP->P->nnz + (2 * myQP->G->nnz) + myQP->G->m;
		kkt_m = myQP->P->n + myQP->G->m;
	}

	myQP->kkt_ = (kkt *)MALLOC(sizeof(kkt));

	myQP->kkt_->kktmatrix = (smat *)MALLOC(sizeof(smat));
	myQP->kkt_->kktmatrix->jc = (qp_int *)MALLOC((kkt_m + 1) * sizeof(qp_int));
	myQP->kkt_->kktmatrix->pr = (qp_real *)MALLOC(kkt_nnz * sizeof(qp_real));
	myQP->kkt_->kktmatrix->ir = (qp_int *)MALLOC(kkt_nnz * sizeof(qp_int));

	SparseMatrixSetup(kkt_m, kkt_m, kkt_nnz, myQP->kkt_->kktmatrix->jc, myQP->kkt_->kktmatrix->ir, myQP->kkt_->kktmatrix->pr, myQP->kkt_->kktmatrix);
	/* Forms the full kkt Matrix ***********
	*	Kkt =  [P   A'	G']
	* 	       [A   0	0 ]		with equality constraints included
	*		   [G	0   -I]
	*    kkt = [P	G']
	*		    [G	-I]			with inequality constraints */
	formkktmatrix_full(myQP->P, myQP->G, myQP->A, myQP->Gt, myQP->At, myQP->kkt_->kktmatrix);

	myQP->kkt_->b = (qp_real *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_real));

	if (Permut)
	{
		myQP->kkt_->P = Permut;
		myQP->stats_->AMD_RESULT = -3;
	}
	else
	{
		/* AMD Ordering */
		myQP->kkt_->P = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));
		double Control[AMD_CONTROL], Info[AMD_INFO];
		amd_l_defaults(Control);
		myQP->stats_->AMD_RESULT = amd_l_order(myQP->kkt_->kktmatrix->n, myQP->kkt_->kktmatrix->jc, myQP->kkt_->kktmatrix->ir, myQP->kkt_->P, Control, Info);

		if (myQP->stats_->AMD_RESULT < 0)
		{
#ifdef MATLAB_MEX_FILE
			PRINT("AMD is not succesful, Using a default permutation matrix \n");
#endif
			for (idx = 0; idx < n + m + p; idx++)
			{
				myQP->kkt_->P[idx] = idx;
			}
		}
		/* amd_l_info(Info); */
		/* AMD Ordering */
	}

	myQP->kkt_->Pinv = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));
	myQP->kkt_->UPattern = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));

	/* Initialise the solver */
	if (!kkt_initialize(myQP))
	{
		myQP->stats_->Flag = QP_KKTFAIL;
		PRINT("Status : %d", QP_KKTFAIL);
	}

	myQP->stats_->ldl_numeric = 0.0;
	myQP->stats_->tsetup = toc(&tsetup);
	return myQP;
}

/*!
 * @brief qpSWIFT entry point Function
 * @param[out] myQP		QP structure with all the fields written
 * @param[in]  n		Number of equality constraints, must be non-zero
 * @param[in]  m		Number of inequality constraints, must be non-zero
 * @param[in]  p		Number of equality constraints, can be zero if none specified
 * @param[in]  Ppr		pointer to the matrix P; can be in either column major or row major
 * @param[in]  Apr		pointer to the matrix A; can be in either column major or row major; can be set ot NULL if not needed
 * @param[in]  Gpr		pointer to the matrix G; can be in either column major or row major
 * @param[in]  c		c vector
 * @param[in]  h		h vector
 * @param[in]  b		b vector; can be set to NULL if not needed
 * @param[in]  Permut	permutation vector of the KKT matrix; can be set to NULL to use the default AMD ordering
 * @param[in]  ordering	ordering of all the three matrices P, A and G; available options are
 * 					    ROW_MAJOR_ORDERING for row major ordering of P, A and G matrices
 * 						COLUMN_MAJOR_ORDERING for column major ordering of P, A and G matrices
 * 	
 * 
 * -> takes input in dense matrix format only \n
 * -> no error checking is performed \n
 * 
 * 
 */

QP *QP_SETUP_dense(qp_int n, qp_int m, qp_int p, qp_real *Ppr, qp_real *Apr, qp_real *Gpr, qp_real *c, qp_real *h, qp_real *b, qp_int *Permut, int ordering)
{

	qp_timer tsetup;
	tic(&tsetup);
	qp_int kkt_nnz, kkt_m;
	qp_int idx;
	QP *myQP;
	myQP = (QP *)MALLOC(sizeof(QP));

	/* Initialise Settings */
	myQP->options = (settings *)MALLOC(sizeof(settings));
	myQP->options->abstol = ABSTOL;
	myQP->options->reltol = RELTOL;
	myQP->options->maxit = MAXIT;
	myQP->options->sigma = SIGMA;
	myQP->options->verbose = VERBOSE;
	/* Initialise Settings */

	/* Initialise Stats */
	myQP->stats_ = (stats *)MALLOC(sizeof(stats));
	myQP->stats_->Flag = QP_FATAL;
	myQP->stats_->IterationCount = 0;
	myQP->stats_->alpha_p = 0.0;
	myQP->stats_->alpha_d = 0.0;
	/* Initialise Stats */

	/* Initalize Matrices */

	myQP->n = n;
	myQP->m = m;

	if (Apr && b && p != 0)
	{
		myQP->p = p;
		myQP->A = (smat *)MALLOC(sizeof(smat));
		myQP->b = b;
		if (ordering == COLUMN_MAJOR_ORDERING)
		{
			densetosparse(myQP->p, myQP->n, Apr, myQP->A);
		}
		else
		{
			densetosparse_ROWMAJOR(myQP->p, myQP->n, Apr, myQP->A);
		}
	}
	else
	{
		myQP->p = 0;
		myQP->A = NULL;
		myQP->At = NULL;
		myQP->b = NULL;
	}

	myQP->P = (smat *)MALLOC(sizeof(smat));
	if (ordering == COLUMN_MAJOR_ORDERING)
	{
		densetosparse(myQP->n, myQP->n, Ppr, myQP->P);
	}
	else
	{
		densetosparse_ROWMAJOR(myQP->n, myQP->n, Ppr, myQP->P);
	}
	myQP->G = (smat *)MALLOC(sizeof(smat));
	if (ordering == COLUMN_MAJOR_ORDERING)
	{
		densetosparse(myQP->m, myQP->n, Gpr, myQP->G);
	}
	else
	{
		densetosparse_ROWMAJOR(myQP->m, myQP->n, Gpr, myQP->G);
	}
	myQP->c = c;
	myQP->h = h;
	myQP->sigma_d = 0.0;

	/* Allocate Memory for Transpose of Matrix */
	if (myQP->A)
	{
		myQP->At = (smat *)MALLOC(sizeof(smat));
		myQP->At->jc = (qp_int *)MALLOC((myQP->A->m + 1) * sizeof(qp_int));
		myQP->At->ir = (qp_int *)MALLOC(myQP->A->nnz * sizeof(qp_int));
		myQP->At->pr = (qp_real *)MALLOC(myQP->A->nnz * sizeof(qp_real));
		SparseMatrixSetup(myQP->A->n, myQP->A->m, myQP->A->nnz, myQP->At->jc, myQP->At->ir, myQP->At->pr, myQP->At);
		SparseMatrixTranspose(myQP->A, myQP->At);
	}

	myQP->Gt = (smat *)MALLOC(sizeof(smat));
	myQP->Gt->jc = (qp_int *)MALLOC((myQP->G->m + 1) * sizeof(qp_int));
	myQP->Gt->ir = (qp_int *)MALLOC(myQP->G->nnz * sizeof(qp_int));
	myQP->Gt->pr = (qp_real *)MALLOC(myQP->G->nnz * sizeof(qp_real));
	SparseMatrixSetup(myQP->G->n, myQP->G->m, myQP->G->nnz, myQP->Gt->jc, myQP->Gt->ir, myQP->Gt->pr, myQP->Gt);
	SparseMatrixTranspose(myQP->G, myQP->Gt);
	/* Allocate Memory for Transpose of Matrix */

	myQP->x = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));
	if (myQP->A)
	{
		myQP->y = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->z = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->s = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->rx = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	if (myQP->A)
	{
		myQP->ry = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->rz = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->delta = (qp_real *)MALLOC((myQP->n + myQP->m + myQP->p) * sizeof(qp_real));
	myQP->delta_x = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	if (myQP->A)
	{
		myQP->delta_y = (qp_real *)MALLOC(myQP->p * sizeof(qp_real));
	}
	myQP->delta_z = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->delta_s = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->ds = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));
	myQP->lambda = (qp_real *)MALLOC(myQP->m * sizeof(qp_real));

	myQP->temp = (qp_real *)MALLOC(myQP->n * sizeof(qp_real));

	/* Initialise KKT Matrix */
	if (myQP->A)
	{
		kkt_nnz = myQP->P->nnz + (2 * myQP->G->nnz) + myQP->G->m + (2 * myQP->A->nnz);
		kkt_m = myQP->P->n + myQP->A->m + myQP->G->m;
	}
	else
	{
		kkt_nnz = myQP->P->nnz + (2 * myQP->G->nnz) + myQP->G->m;
		kkt_m = myQP->P->n + myQP->G->m;
	}

	myQP->kkt_ = (kkt *)MALLOC(sizeof(kkt));

	myQP->kkt_->kktmatrix = (smat *)MALLOC(sizeof(smat));
	myQP->kkt_->kktmatrix->jc = (qp_int *)MALLOC((kkt_m + 1) * sizeof(qp_int));
	myQP->kkt_->kktmatrix->pr = (qp_real *)MALLOC(kkt_nnz * sizeof(qp_real));
	myQP->kkt_->kktmatrix->ir = (qp_int *)MALLOC(kkt_nnz * sizeof(qp_int));

	SparseMatrixSetup(kkt_m, kkt_m, kkt_nnz, myQP->kkt_->kktmatrix->jc, myQP->kkt_->kktmatrix->ir, myQP->kkt_->kktmatrix->pr, myQP->kkt_->kktmatrix);
	/* Forms the full kkt Matrix  ********
	*	Kkt =  [P   A'	G']
	* 	       [A   0	0 ]		with equality constraints included
	*		   [G	0   -I]
	*    kkt = [P	G']
	*		    [G	-I]			with inequality constraints */
	formkktmatrix_full(myQP->P, myQP->G, myQP->A, myQP->Gt, myQP->At, myQP->kkt_->kktmatrix);

	myQP->kkt_->b = (qp_real *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_real));

	if (Permut)
	{
		myQP->kkt_->P = Permut;
		myQP->stats_->AMD_RESULT = -3;
	}
	else
	{
		/* AMD Ordering */
		myQP->kkt_->P = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));
		double Control[AMD_CONTROL], Info[AMD_INFO];
		amd_l_defaults(Control);
		myQP->stats_->AMD_RESULT = amd_l_order(myQP->kkt_->kktmatrix->n, myQP->kkt_->kktmatrix->jc, myQP->kkt_->kktmatrix->ir, myQP->kkt_->P, Control, Info);

		if (myQP->stats_->AMD_RESULT < 0)
		{
#ifdef MATLAB_MEX_FILE
			PRINT("AMD is not succesful, Using a default permutation matrix \n");
#endif
			for (idx = 0; idx < n + m + p; idx++)
			{
				myQP->kkt_->P[idx] = idx;
			}
		}
		/* amd_l_info(Info); */
		/* AMD Ordering */
	}

	myQP->kkt_->Pinv = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));
	myQP->kkt_->UPattern = (qp_int *)MALLOC((myQP->m + myQP->n + myQP->p) * sizeof(qp_int));

	/* Initialise the solver */
	if (!kkt_initialize(myQP))
	{
		myQP->stats_->Flag = QP_KKTFAIL;
		PRINT("Status : %d", QP_KKTFAIL);
	}

	myQP->stats_->ldl_numeric = 0.0;
	myQP->stats_->tsetup = toc(&tsetup);
	return myQP;
}

/*!
 * @brief qpSWIFT main function
 *
 * @param[in]  myQP			QP structure with all the fields written
 * @param[out] ExitCode		Number of equality constraints, must be non-zero
 * 						
 * all the iterations are performed here
 * must be called after QP_SETUP or QP_SETUP_dense function only
 * 
 * ExitCode = 0 => Optimal Solution Found  \n
 * ExitCode = 1 => Failure in solving LDL' factorization \n
 * ExitCode = 2 => Maximum Number of Iterations Exceeded \n
 * ExitCode = 3 => Unknown Problem in Solver \n
 * 
 */
qp_int QP_SOLVE(QP *myQP)
{
	qp_timer tsolve;
	tic(&tsolve);
	qp_timer kkt_t;
	qp_real kkt_time = 0;
	qp_int idx;

	qp_int Flag_kkt;

#ifndef MATLAB_MEX_FILE
	if (myQP->options->verbose > 0)
	{
		PRINT("****qpSWIFT : Sparse Quadratic Programming Solver****\n\n");
		PRINT("================Data Statistics======================\n");
	}
#endif

/*	#ifdef Py_PYTHON_H
*		if (myQP->options->verbose > 0)
*		{
*			PRINT("****qpSWIFT : Sparse Quadratic Programming Solver****\n\n");
*			PRINT("================Data Statistics======================\n");
*		}
*	#endif
*/
	if (myQP->stats_->Flag != QP_KKTFAIL)
	{

		for (idx = 0; idx < myQP->options->maxit; idx++)
		{

			/* Computes the residuals [rx;rz] */

			computeresiduals(myQP);

			/* Evaluate Objective Value Function */

			myQP->stats_->fval = obj_value(myQP->P, myQP->c, myQP->x, myQP->temp);

			if (myQP->options->verbose > 0)
			{
				PRINT("It: %ld || pcost : %e || rx:%e   ||  ry:%e ||  rz:%e || mu:%e\n", myQP->stats_->IterationCount, myQP->stats_->fval, myQP->stats_->n_rx, myQP->stats_->n_ry, myQP->stats_->n_rz, myQP->stats_->n_mu);
			}

			/* Checks Exit condition if rx < ABSTOL rz < FEASTOl and s'z/m < 1e-6 */
			if (myQP->p)
			{
				if (myQP->stats_->n_rx < myQP->options->reltol / sqrt(3.0) && myQP->stats_->n_rz < myQP->options->reltol / sqrt(3.0) && myQP->stats_->n_ry < myQP->options->reltol / sqrt(3.0) && myQP->stats_->n_mu < myQP->options->abstol)
				{
					myQP->stats_->Flag = QP_OPTIMAL;
					break;
				}
			}
			else
			{
				if (myQP->stats_->n_rx < myQP->options->reltol / sqrt(3.0) && myQP->stats_->n_rz < myQP->options->reltol / sqrt(3.0) && myQP->stats_->n_mu < myQP->options->abstol)
				{
					myQP->stats_->Flag = QP_OPTIMAL;
					break;
				}
			}

			/* Updates lambda and mu */
			formlambda(myQP->lambda, myQP->s, myQP->z, myQP->m);
			myQP->mu = innerproduct(myQP->lambda, myQP->lambda, myQP->m) / myQP->m;

			if (myQP->options->sigma > myQP->sigma_d)
			{
				form_ds(myQP->ds, myQP->lambda, myQP->delta_s, myQP->delta_z, myQP->options->sigma, myQP->mu, myQP->m, QP_PURE_NEWTON_STEP);

				if (myQP->stats_->IterationCount == 0)
				{
					updatekktmatrix(myQP->kkt_->kktmatrix, myQP->s, myQP->z, myQP->delta_s, myQP->delta_z, myQP->stats_->alpha_p, myQP->stats_->alpha_d, myQP->m, myQP->n, myQP->p, 0);
				}
				else
				{
					updatekktmatrix(myQP->kkt_->kktmatrix, myQP->s, myQP->z, myQP->delta_s, myQP->delta_z, myQP->stats_->alpha_p, myQP->stats_->alpha_d, myQP->m, myQP->n, myQP->p, 0);
				}
				updatekktmatrix_b(myQP->kkt_->b, myQP->rx, myQP->ry, myQP->rz, myQP->ds, myQP->z, myQP->n, myQP->m, myQP->p);

				tic(&kkt_t);
				Flag_kkt = kktsolve_1(myQP);
				if (!Flag_kkt)
				{
					myQP->stats_->Flag = QP_KKTFAIL;
					break;
				}

				kkt_time += toc(&kkt_t);

				findsteplength(myQP->s, myQP->delta_s, myQP->z, myQP->delta_z, myQP->m, &(myQP->stats_->alpha_p), &(myQP->stats_->alpha_d));

				myQP->rho = formrho(myQP->s, myQP->delta_s, myQP->z, myQP->delta_z, myQP->stats_->alpha_p, myQP->stats_->alpha_d, myQP->m);
				myQP->options->sigma = MAX(myQP->sigma_d, MIN(1, myQP->rho) * (MIN(1, myQP->rho)) * (MIN(1, myQP->rho)));
				form_ds(myQP->ds, myQP->lambda, myQP->delta_s, myQP->delta_z, myQP->options->sigma, myQP->mu, myQP->m, QP_CENTERING_CORRECTOR_STEP);
				updatekktmatrix_b(myQP->kkt_->b, myQP->rx, myQP->ry, myQP->rz, myQP->ds, myQP->z, myQP->n, myQP->m, myQP->p);
				myQP->stats_->resolve_kkt = 0;
			}
			else
			{
				myQP->options->sigma = myQP->sigma_d;
				form_ds(myQP->ds, myQP->lambda, myQP->delta_s, myQP->delta_z, myQP->options->sigma, myQP->mu, myQP->m, QP_CENTERING_STEP);
				updatekktmatrix(myQP->kkt_->kktmatrix, myQP->s, myQP->z, myQP->delta_s, myQP->delta_z, myQP->stats_->alpha_p, myQP->stats_->alpha_d, myQP->m, myQP->n, myQP->p, 0);
				updatekktmatrix_b(myQP->kkt_->b, myQP->rx, myQP->ry, myQP->rz, myQP->ds, myQP->z, myQP->n, myQP->m, myQP->p);
				myQP->stats_->resolve_kkt = 1;
			}
            
			

			tic(&kkt_t);
			kktsolve_2(myQP);

			kkt_time += toc(&kkt_t);

			findsteplength(myQP->s, myQP->delta_s, myQP->z, myQP->delta_z, myQP->m, &(myQP->stats_->alpha_p), &(myQP->stats_->alpha_d));
			myQP->stats_->alpha_p = MIN(0.99 * myQP->stats_->alpha_p, 1.0);
			myQP->stats_->alpha_d = MIN(0.99 * myQP->stats_->alpha_d, 1.0);

			updatevariables(myQP->x, myQP->delta_x, myQP->stats_->alpha_p, myQP->n);
			updatevariables(myQP->y, myQP->delta_y, myQP->stats_->alpha_d, myQP->p);
			updatevariables(myQP->s, myQP->delta_s, myQP->stats_->alpha_p, myQP->m);
			updatevariables(myQP->z, myQP->delta_z, myQP->stats_->alpha_d, myQP->m);
			myQP->stats_->IterationCount++;

			if (myQP->options->verbose > 0)
			{
				PRINT("      || Primal Step Size : %f || Dual Step Size   : %f\n", myQP->stats_->alpha_p, myQP->stats_->alpha_d);
			}
		}

		if (myQP->stats_->IterationCount == myQP->options->maxit)
		{
			myQP->stats_->Flag = QP_MAXIT;
		}
	}

	myQP->stats_->tsolve = toc(&tsolve);
	myQP->stats_->kkt_time = kkt_time;

	if (myQP->options->verbose > 0)
	{
		if (myQP->stats_->Flag == QP_OPTIMAL)
		{
			PRINT("\nOptimal Solution Found\n");
			PRINT("Solve Time     : %f ms\n", (myQP->stats_->tsolve + myQP->stats_->tsetup) * 1000.0);
			PRINT("KKT_Solve Time : %f ms\n", myQP->stats_->kkt_time * 1000.0);
			PRINT("LDL Time       : %f ms\n", myQP->stats_->ldl_numeric * 1000.0);
			PRINT("Iterations     : %ld\n\n", myQP->stats_->IterationCount);
		}
		if (myQP->stats_->Flag == QP_MAXIT)
		{
			PRINT("\nMaximum Iterations reached\n");
			PRINT("Solve Time     : %f ms\n", myQP->stats_->tsolve * 1000.0);
			PRINT("KKT_Solve Time : %f ms\n", myQP->stats_->kkt_time * 1000.0);
			PRINT("LDL Time       : %f ms\n", myQP->stats_->ldl_numeric * 1000.0);
			PRINT("Iterations     : %ld\n\n", myQP->stats_->IterationCount);
		}

		if (myQP->stats_->Flag == QP_FATAL)
		{
			PRINT("\nUnknown Error Detected\n\n");
		}

		if (myQP->stats_->Flag == QP_KKTFAIL)
		{
			PRINT("\nLDL Factorization fail\n\n");
		}
	}

	return myQP->stats_->Flag;
}

/* Solver Clean Up Routine
* Clears all the memory except the input arguments of QP_SETUP function
* Cannot Access Solution once this function is invoked */

/*!
 * @brief qpSWIFT exit function
 *
 * @param[in]  myQP			QP structure with all the fields written
 * 						
 * all the allocated memory is cleared \n
 * must be called after QP_SETUP, QP_SOLVE functions only \n
 * Clears all the memory except the input arguments of QP_SETUP function \n
 * 
 */

void QP_CLEANUP(QP *myQP)
{

	/* FREE myQP Vectors */
	FREE(myQP->x);
	FREE(myQP->z);
	FREE(myQP->s);
	FREE(myQP->delta);
	FREE(myQP->delta_x);
	FREE(myQP->delta_z);
	FREE(myQP->delta_s);
	FREE(myQP->rx);
	FREE(myQP->rz);
	FREE(myQP->ds);
	FREE(myQP->lambda);
	FREE(myQP->temp);

	/* Free myQP Matrices */
	FREE(myQP->P);
	FREE(myQP->G);
	if (myQP->A)
	{
		FREE(myQP->A);
		FREE(myQP->At->ir);
		FREE(myQP->At->jc);
		FREE(myQP->At->pr);
		FREE(myQP->At);
		FREE(myQP->y);
		FREE(myQP->delta_y);
		FREE(myQP->ry);
	}

	FREE(myQP->Gt->ir);
	FREE(myQP->Gt->jc);
	FREE(myQP->Gt->pr);
	FREE(myQP->Gt);

	/* FREE myQP->kkt Structure */
	FREE(myQP->kkt_->kktmatrix->ir);
	FREE(myQP->kkt_->kktmatrix->jc);
	FREE(myQP->kkt_->kktmatrix->pr);
	FREE(myQP->kkt_->kktmatrix);

	/* Free myQP->kkt vectors */
	FREE(myQP->kkt_->b);
	FREE(myQP->kkt_->Parent);
	FREE(myQP->kkt_->Flag);
	FREE(myQP->kkt_->Lnz);
	FREE(myQP->kkt_->Li);
	FREE(myQP->kkt_->Lp);
	FREE(myQP->kkt_->Lti);
	FREE(myQP->kkt_->Ltp);
	FREE(myQP->kkt_->Pattern);
	FREE(myQP->kkt_->UPattern);
	FREE(myQP->kkt_->Y);
	FREE(myQP->kkt_->Lx);
	FREE(myQP->kkt_->D);
	FREE(myQP->kkt_->Pinv);

	/* FREE Permutation Matrix */
	if (myQP->stats_->AMD_RESULT != -3)
	{
		FREE(myQP->kkt_->P);
	}
		

	FREE(myQP->kkt_);

	/* FREE Settings */
	FREE(myQP->options);

	/* FREE Statistics */
	FREE(myQP->stats_);

	/* FREE myQP structure */
	FREE(myQP);
}


/*!
 * @brief qpSWIFT exit function
 *
 * @param[in]  myQP			QP structure with all the fields written
 * 						
 * 
 * all the allocated memory is cleared \n
 * must be called after QP_SETUP_dense, QP_SOLVE functions only \n
 * Clears all the memory except the input arguments of QP_SETUP function \n
 * 
 * 
 */


void QP_CLEANUP_dense(QP *myQP)
{

	/* FREE myQP Vectors */
	FREE(myQP->x);
	FREE(myQP->z);
	FREE(myQP->s);
	FREE(myQP->delta);
	FREE(myQP->delta_x);
	FREE(myQP->delta_z);
	FREE(myQP->delta_s);
	FREE(myQP->rx);
	FREE(myQP->rz);
	FREE(myQP->ds);
	FREE(myQP->lambda);
	FREE(myQP->temp);

	/* Free myQP Matrices */
	FREE(myQP->P->pr);
	FREE(myQP->P->jc);
	FREE(myQP->P->ir);
	FREE(myQP->P);
	FREE(myQP->G->pr);
	FREE(myQP->G->jc);
	FREE(myQP->G->ir);
	FREE(myQP->G);
	if (myQP->A)
	{
		FREE(myQP->A->pr);
		FREE(myQP->A->jc);
		FREE(myQP->A->ir);
		FREE(myQP->A);
		FREE(myQP->At->ir);
		FREE(myQP->At->jc);
		FREE(myQP->At->pr);
		FREE(myQP->At);
		FREE(myQP->y);
		FREE(myQP->delta_y);
		FREE(myQP->ry);
	}

	FREE(myQP->Gt->ir);
	FREE(myQP->Gt->jc);
	FREE(myQP->Gt->pr);
	FREE(myQP->Gt);

	/* FREE myQP->kkt Structure */
	FREE(myQP->kkt_->kktmatrix->ir);
	FREE(myQP->kkt_->kktmatrix->jc);
	FREE(myQP->kkt_->kktmatrix->pr);
	FREE(myQP->kkt_->kktmatrix);

	/* Free myQP->kkt vectors */
	FREE(myQP->kkt_->b);
	FREE(myQP->kkt_->Parent);
	FREE(myQP->kkt_->Flag);
	FREE(myQP->kkt_->Lnz);
	FREE(myQP->kkt_->Li);
	FREE(myQP->kkt_->Lp);
	FREE(myQP->kkt_->Lti);
	FREE(myQP->kkt_->Ltp);
	FREE(myQP->kkt_->Pattern);
	FREE(myQP->kkt_->UPattern);
	FREE(myQP->kkt_->Y);
	FREE(myQP->kkt_->Lx);
	FREE(myQP->kkt_->D);
	FREE(myQP->kkt_->Pinv);

	/* FREE Permutation Matrix */
	if (myQP->stats_->AMD_RESULT != -3)
	{
		FREE(myQP->kkt_->P);
	}
		

	FREE(myQP->kkt_);

	/* FREE Settings */
	FREE(myQP->options);

	/* FREE Statistics */
	FREE(myQP->stats_);

	/* FREE myQP structure */
	FREE(myQP);
}

/*! @file */
