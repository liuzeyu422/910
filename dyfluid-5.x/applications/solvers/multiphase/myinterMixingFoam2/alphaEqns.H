{
    word alphaScheme("div(phi,alpha)");
    word alpharScheme("div(phirb,alpha)");

    surfaceScalarField phir
    (
        IOobject
        (
            "phir",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        phic*interface.nHatf()
    );

    // 获取 Δt 限幅后的体积分率源（[1/s]）
    Pair<tmp<volScalarField> > vDotAlphal = mixture->vDotAlphal();
    const volScalarField& vDotcAlphal = vDotAlphal[0]();   // condensation (zero)
    const volScalarField& vDotvAlphal = vDotAlphal[1]();   // vaporization/pyrolysis
    const volScalarField vDotvmcAlphal(vDotvAlphal - vDotcAlphal);

    // S1：在 MULES 预解/修正阶段不引入源项（Sp=0）
    volScalarField SpZero
    (
        IOobject
        (
            "SpZero",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless/dimTime, 0.0)
    );

    tmp<surfaceScalarField> talphaPhi;

    if (MULESCorr)
    {
        // 预解：仅做对流+时间推进，不含任何源项
        fvScalarMatrix alpha1Eqn
        (
            fv::EulerDdtScheme<scalar>(mesh).fvmDdt(alpha1)
          + fv::gaussConvectionScheme<scalar>
            (
                mesh,
                phi,
                upwind<scalar>(mesh, phi)
            ).fvmDiv(phi, alpha1)
        );

        alpha1Eqn.solve();

        Info<< "Phase-1 volume fraction = "
            << alpha1.weightedAverage(mesh.Vsc()).value()
            << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
            << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
            << endl;

        talphaPhi = alpha1Eqn.flux();
    }

    volScalarField alpha10("alpha10", alpha1);

    for (int aCorr=0; aCorr<nAlphaCorr; aCorr++)
    {
        tmp<surfaceScalarField> talphaPhiCorr
        (
            fvc::flux(phi, alpha1, alphaScheme)
          + fvc::flux(-fvc::flux(-phir, alpha2, alpharScheme), alpha1, alpharScheme)
          + fvc::flux(-fvc::flux(-phir, alpha3, alpharScheme), alpha1, alpharScheme)
        );

        if (MULESCorr)
        {
            talphaPhiCorr.ref() -= talphaPhi();

            volScalarField alpha100("alpha100", alpha10);
            alpha10 = alpha1;

            // 修正：不带相变源，保持通量校正与限幅
            MULES::correct
            (
                geometricOneField(),
                alpha1,
                talphaPhi.ref(),
                talphaPhiCorr.ref(),
                SpZero,                                 // Sp = 0
                (divU*(alpha10 - alpha100))(),          // Su = divU*(α10-α100)
                1,
                0
            );

            if (aCorr == 0)
            {
                talphaPhi.ref() += talphaPhiCorr();
            }
            else
            {
                alpha1 = 0.5*alpha1 + 0.5*alpha10;
                talphaPhi.ref() += 0.5*talphaPhiCorr();
            }
        }
        else
        {
            // 显式路径：同样不引入相变源
            MULES::explicitSolve
            (
                geometricOneField(),
                alpha1,
                phi,
                talphaPhiCorr.ref(),
                SpZero,                   // Sp = 0
                (divU*alpha1)(),          // Su = divU*alpha1
                1,
                0
            );

            talphaPhi = talphaPhiCorr;
        }
    }

    for (int gCorr=0; gCorr<nAlphaCorr; gCorr++)
    {
        // limiter for all alphas
        scalarField allLambda(mesh.nFaces(), 1.0);

        slicedSurfaceScalarField lambda
        (
            IOobject
            (
                "lambda",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            mesh, dimless, allLambda, false
        );

        // full convection fluxes
        surfaceScalarField alphaPhi1
        (
            fvc::flux(phi, alpha1, alphaScheme)
          + fvc::flux(-fvc::flux(-phir, alpha2, alpharScheme), alpha1, alpharScheme)
          + fvc::flux(-fvc::flux(-phir, alpha3, alpharScheme), alpha1, alpharScheme)
        );
        surfaceScalarField alphaPhi1BD( upwind<scalar>(mesh, phi).flux(alpha1) );
        alphaPhi1 -= alphaPhi1BD;

        if (LTS)
        {
            const volScalarField& rDeltaT = fv::localEulerDdt::localRDeltaT(mesh);
            MULES::limiter
            (
                allLambda, rDeltaT, geometricOneField(),
                alpha1, alphaPhi1BD, alphaPhi1, zeroField(), zeroField(), 1, 0
            );
        }
        else
        {
            MULES::limiter
            (
                allLambda, 1.0/runTime.deltaT().value(), geometricOneField(),
                alpha1, alphaPhi1BD, alphaPhi1, zeroField(), zeroField(), 1, 0
            );
        }

        // alpha2 flux
        surfaceScalarField alphaPhi2
        (
            fvc::flux(phi, alpha2, alphaScheme)
          + fvc::flux(-fvc::flux(phir, alpha1, alpharScheme), alpha2, alpharScheme)
        );
        surfaceScalarField alphaPhi2BD( upwind<scalar>(mesh, phi).flux(alpha2) );
        alphaPhi2 -= alphaPhi2BD;

        if (LTS)
        {
            const volScalarField& rDeltaT = fv::localEulerDdt::localRDeltaT(mesh);
            MULES::limiter
            (
                allLambda, rDeltaT, geometricOneField(),
                alpha2, alphaPhi2BD, alphaPhi2, zeroField(), zeroField(), 1, 0
            );
        }
        else
        {
            MULES::limiter
            (
                allLambda, 1.0/runTime.deltaT().value(), geometricOneField(),
                alpha2, alphaPhi2BD, alphaPhi2, zeroField(), zeroField(), 1, 0
            );
        }

        // limited fluxes
        alphaPhi1 = alphaPhi1BD + lambda*alphaPhi1;
        alphaPhi2 = alphaPhi2BD + lambda*alphaPhi2;

        // 最终：仅在此处一次性施加源项 -vDotvAlphal
        const volScalarField aGate = pos(alpha1 - scalar(1e-6));
        fvScalarMatrix alpha1Eqn( fvm::ddt(alpha1) + fvc::div(alphaPhi1) - aGate*vDotvAlphal );
        alpha1Eqn.solve();

        // diffusion between alpha2 <-> alpha3
        volScalarField Dc23(D23*max(alpha3, scalar(0))*pos(alpha2));
        volScalarField Dc32(D23*max(alpha2, scalar(0))*pos(alpha3));
        alphaPhi2 -= fvc::interpolate(Dc32)*mesh.magSf()*fvc::snGrad(alpha1);

        fvScalarMatrix alpha2Eqn
        (
            fvm::ddt(alpha2)
          + fvc::div(alphaPhi2)
          - fvm::laplacian(Dc23 + Dc32, alpha2)
        );
        alpha2Eqn.solve();

        // ----------------- ★ 关键新增：有界 + 闭合护栏 -----------------
        // α1 ∈ [0,1]
        alpha1 = min(max(alpha1, scalar(0)), scalar(1));
        // α2 ∈ [0, 1-α1]
        alpha2 = min(max(alpha2, scalar(0)), scalar(1) - alpha1);
        // α3 = 1 - α1 - α2  (自然非负且 ≤1)
        alpha3 = scalar(1) - alpha1 - alpha2;

        alpha1.correctBoundaryConditions();
        alpha2.correctBoundaryConditions();
        alpha3.correctBoundaryConditions();
        // --------------------------------------------------------------

        // update fluxes for mixture properties
        rhoPhi =
              alphaPhi1*(rho1 - rho3)
            + (alphaPhi2 + alpha2Eqn.flux())*(rho2 - rho3)
            + phi*rho3;

        /*rhoCpPhi =
              alphaPhi1*(rho1*cp1 - rho3*cp3)
            + (alphaPhi2 + alpha2Eqn.flux())*(rho2*cp2 - rho3*cp3)
            + phi*rho3*cp3;*/
    }

    Info<< "Liquid phase volume fraction = "
        << alpha1.weightedAverage(mesh.V()).value()
        << "  Min(" << alpha1.name() << ") = " << min(alpha1).value()
        << "  Max(" << alpha1.name() << ") = " << max(alpha1).value()
        << endl;

    Info<< "N2 phase volume fraction = "
        << alpha2.weightedAverage(mesh.V()).value()
        << "  Min(" << alpha2.name() << ") = " << min(alpha2).value()
        << "  Max(" << alpha2.name() << ") = " << max(alpha2).value()
        << endl;
}

