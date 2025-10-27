include("basicUtils.jl")

n = 5

X = rand(n, 2)

#print(linePointOrientationMatrix(X))

function CH_triangle_naive(X)
    n = size(X)[1]
    R = zeros(Int64,n)
    #fig = plot(ratio = 1)
    for i = 1:n
        for j = 1:n
            for k = 1:n
                for l = 1:n
                    if i!=j && i!=k && i!=l
                        L1 = linePointOrientation(X[k,:],X[l,:],X[i,:])
                        L2 = linePointOrientation(X[l,:],X[j,:],X[i,:])
                        L3 = linePointOrientation(X[j,:],X[k,:],X[i,:])
                        if L1 == L2 == L3 == 1
                            plot!([X[i,1],X[i,2]],label = false, color = :red)
                            R[i] = 1
                        end
                    end
                end
            end
        end
    end
    #display(fig)
    return X[ R .== 0, : ]
end

fig = plot(ratio = 1)

scatter!(X[:,1], X[:,2], label = false, color = :black)

H = CH_triangle_naive(X)
print(H)

display(fig)