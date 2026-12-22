function compliance(OPT::OPT_struct, FE::FE_struct)
    #
    # This function computes the mean compliance and its sensitivities
    # based on the last finite element analysis
    #
    ## =======================================================
    # # compute the compliance
    c = dot(FE.U, FE.P)
    # compute the design sensitivity
    # dc/d(rho_e) = - dpen_e * ue' * Ke * ue   (summed over the load cases)
    grad_c_ = zeros(FE.n_elem)
    for iload in 1:FE.nloads, e in 1:FE.n_elem
        Ue = FE.U[Int.(FE.edofMat[e, :]), iload]
        grad_c_[e] -= OPT.dpen_rho_e[e] * dot(Ue, FE.Ke[:, :, e] * Ue)
    end
    ## =======================================================

    grad_c = transpose(OPT.H) * (OPT.diff_Hea .* grad_c_)  # filter + projection
    #----------------------

    # save these values in the OPT structure
    OPT.compliance = c
    OPT.grad_compliance = grad_c
    return c, grad_c, OPT
end